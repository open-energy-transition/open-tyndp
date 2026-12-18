# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT

"""
Compare the simplified SB network with the TYNDP 2026 CBA market model (MM) and derive the
corrections that align the CBA reference network with the MM.

The SB inputs of a weather-scenario run correspond to the MM run of the same weather
scenario. Energies are compared over the 8736 hours of the MM: SB energies are rescaled from
the snapshot weightings of the network. Only MM nodes of the SB network are compared. Each
topic is written to its own sheet, rows within tolerance are omitted. Rows hold the SB and the
MM value, their difference (MM - SB), whether the correction is applied (`applied`) and why
(`reason`).

- `capacities`: Installed capacity per node and MM technology, mapped by
  `data/cba/market_model_technology_map.csv` (MW, the `hydrogen` sheet of the MM in MWH2
  except for the electric capacity of the `Share RES` and `Dedicated RES` electrolysers). The
  MM books dedicated RES generators only through their electrolysers, so they are not mapped.
  A difference is applied by scaling the `p_nom` of all mapped components of the node and
  technology by MM / SB, i.e. distributed proportionally to `p_nom`. It is reported only if
  the MM has no such node, or the MM books capacity of the same fuel as biofuel at the node
  (e.g. `Hard Coal biofuel`). Technologies that the SB lacks at a node are added to the CBA
  reference network (never to the SB network): stranded dedicated RES generators of the node
  (on a bus without links) are moved to the grid bus, otherwise a copy of a mapped component
  is added with the MM capacity. The template is the component at the same node, else in the
  same country, else the nearest one, so its efficiency, costs and profile are kept. Added
  capacity is reported only if the SB network has no carrier of the technology (e.g. solar
  thermal), the MM capacity is idle or the buses of the copy are not unique.
- `demand`: Annual native demand per node and carrier (MWh), for each carrier in `DEMANDS`.
  Like the MM native demand, the SB native demand is the exogenous load plus the dispatched
  demand the MM counts as native: EV charging and hybrid heat pumps for electricity; H2 for
  power, e-fuels and hybrid boilers for H2. A difference is applied to the exogenous loads,
  by scaling them or adding a copy of one at nodes without, see `compare_carrier_demand`. H2
  nodes with dispatched demand are reported only, as that demand is a dispatch result.
- `capacity_factors`: Available-energy capacity factor of wind, solar and run-of-river per node.
  The MM capacity factor is the annual generation (including dumped energy) over installed
  capacity and hours, the SB one the mean `p_max_pu` weighted by `p_nom`. A difference scales
  `p_max_pu` by a factor that, after clipping at 1, matches the MM energy. All-zero SB wind and
  run-of-river profiles are set to the constant MM capacity factor, all-zero solar profiles are
  reported only. Corrections to a capacity factor above a plausible bound per technology or by
  more than a factor of 2 are flagged `implausible` and logged as warning, but applied.
- `inflows`: Annual natural inflow of storage hydro per node and technology (MWh). The MM books
  the storage losses on the pump: reservoir and pondage inflow is their generation, open-loop
  pumped storage inflow is the turbine generation minus the pumped energy times the SB
  round-trip efficiency. The inflow ranges up to this value plus the hydro spillage of the
  node. An SB inflow outside the range is scaled to its nearest bound, unless the MM has no
  capacity or a non-positive inflow of the technology at the node.
- `efficiencies`: Electrolyser efficiency (MM H2 over electric capacity) and battery and
  closed-loop pumped storage round-trip efficiencies (MM annual discharge over charge) per
  country. Reported only.
- `import_corridors`: H2 import corridors (MM cross-border flows from supply nodes outside
  the model). The SB link capacity is aligned to the MM maximum flow. The maximum flow is a
  lower bound of the MM corridor capacity, so these rows are flagged `transparency_report`.
- `technologies`: Technologies per node with capacity in only one of SB and MM, and MM
  technologies without a mapping. Reported only.
- `adjustments`: Applied corrections per component (`component`, `name`, `attribute`,
  `operation` (`scale`, `set` or `add_component`), `value`, `topic`), read by
  `fix_reference_sb_to_cba`.

**Inputs**

- `resources/cba/networks/simple_{horizon}.nc`: Simplified SB network with its dispatch
- `resources/cba/market_outputs_{horizon}.csv`: MM yearly results of the run's weather scenario
- `data/cba/market_model_technology_map.csv`: Mapping of SB components to MM technologies

**Outputs**

- `resources/cba/sb_to_cba_corrections_{horizon}.xlsx`: Comparison per topic and applied
  adjustments
"""

import logging
from typing import NamedTuple

import numpy as np
import pandas as pd
import pypsa

from scripts._helpers import configure_logging, set_scenario_config

logger = logging.getLogger(__name__)

MM_HOURS = 8736
GWH = 1e3
CF_TECHNOLOGIES = [
    "Wind Onshore",
    "Wind Offshore",
    "Solar (Photovoltaic)",
    "Run-of-River",
]
CONSTANT_PROFILE_TECHNOLOGIES = ["Wind Onshore", "Wind Offshore", "Run-of-River"]
INFLOWS = pd.DataFrame(
    [
        ("StorageUnit", "hydro-reservoir", "inflow", "Reservoir"),
        ("StorageUnit", "hydro-pondage", "inflow", "Pondage"),
        ("Generator", "hydro-reservoir-inflows", "p_nom", "Reservoir"),
        ("Generator", "hydro-pondage-inflows", "p_nom", "Pondage"),
        (
            "Generator",
            "hydro-phs-inflows",
            "p_nom",
            "Pump Storage - Open Loop (turbine)",
        ),
    ],
    columns=["component", "carrier", "attribute", "technology"],
)
OPEN_LOOP_LINKS = ["hydro-phs-pump", "hydro-phs-turbine"]
OPEN_LOOP = ("Pump Storage - Open Loop (pump)", "Pump Storage - Open Loop (turbine)")


class Demand(NamedTuple):
    carrier: str
    bus_carrier: str
    sheet: str
    exogenous: list[str]
    dispatched: list[str]
    report_dispatched: bool


DEMANDS = [
    Demand(
        "electricity",
        "AC",
        "power",
        ["electricity", "electricity prosumer", "electricity prosumer btm"],
        ["BEV charger", "V2G", "CH4 hybrid air heat pump", "H2 hybrid air heat pump"],
        False,
    ),
    Demand(
        "hydrogen",
        "H2",
        "hydrogen",
        ["H2 exogenous demand"],
        [
            "H2 hybrid H2 boiler",
            "H2 to e-liquids",
            "H2 to sng",
            "h2-ccgt",
            "h2-ocgt",
            "h2-fuel-cell",
        ],
        True,
    ),
]

ROUND_TRIPS = {
    "battery round trip": (
        ["battery charger", "home battery charger"],
        ["battery discharger", "home battery discharger"],
        "Battery Storage charge (load)",
        "Battery Storage discharge (gen.)",
    ),
    "pumped storage closed loop round trip": (
        ["hydro-phs-pure-pump"],
        ["hydro-phs-pure-turbine"],
        "Pump Storage - Closed Loop (pump)",
        "Pump Storage - Closed Loop (turbine)",
    ),
}
COMPARISON = ["sb", "mm", "difference"]
DECISION = ["applied", "reason"]
BIOFUEL_SUFFIX = " biofuel"
CHECKED_TECHNOLOGIES = ["Electrolyser (gen.)"]
PLAUSIBLE_CAPACITY_FACTORS = {
    "Wind Onshore": 0.5,
    "Wind Offshore": 0.6,
    "Solar (Photovoltaic)": 0.3,
    "Run-of-River": 0.7,
}
PLAUSIBLE_CHANGE = 2.0
DEDICATED_RES = "-dres"
NO_SB_CAPACITY = "no SB capacity to scale"
ADJUSTMENT_COLUMNS = ["component", "name", "attribute", "operation", "value", "topic"]


def mm_values(
    mm: pd.DataFrame, sheet: str, output: str, technology: str | None = None
) -> pd.Series:
    """Return the MM values of `sheet` whose output starts with `output`, per node, and per technology if `technology` is not given."""
    df = mm[(mm["sheet"] == sheet) & mm["output"].str.startswith(output)]
    if technology is not None:
        return df[df["technology"] == technology].groupby("node")["value"].sum()
    return df.groupby(["node", "technology"])["value"].sum()


def mm_nodes(mm: pd.DataFrame, sheet: str) -> pd.Index:
    """Return the nodes of an MM sheet."""
    return pd.Index(mm.loc[mm["sheet"] == sheet, "node"].unique())


def node_country(nodes: pd.Index) -> pd.Index:
    """Return the country of node names, e.g. `DE` for `DEh2Z1` and `IT` for `IB_ITh2`."""
    return pd.Index(nodes).str.removeprefix("IB_").str[:2]


def energy(n: pypsa.Network, power: pd.DataFrame) -> pd.Series:
    """Return the annual energy of a power time series over the MM hours."""
    weights = n.snapshot_weightings.generators
    return power.mul(weights, axis=0).sum() * MM_HOURS / weights.sum()


def compare(sb: pd.Series, mm: pd.Series) -> pd.DataFrame:
    """Return SB and MM values on the union of their indexes, with the difference MM - SB."""
    df = pd.concat({"sb": sb, "mm": mm}, axis=1).fillna(0.0)
    return df.assign(difference=df["mm"] - df["sb"])


def exceeds(
    df: pd.DataFrame, relative_tolerance: float, absolute_tolerance: float = 0.0
) -> pd.Series:
    """Return whether the difference exceeds both tolerances, relative to the larger value."""
    scale = df[["sb", "mm"]].abs().max(axis=1)
    deviation = df["difference"].abs()
    return (deviation > absolute_tolerance) & (deviation > relative_tolerance * scale)


def by_difference(df: pd.DataFrame) -> pd.DataFrame:
    """Return the rows sorted by descending absolute difference."""
    return df.reindex(df["difference"].abs().sort_values(ascending=False).index)


def scale_adjustments(
    components: pd.DataFrame, factors: pd.Series, attribute: str, topic: str
) -> pd.DataFrame:
    """Return `scale` adjustments of `attribute` for the components of each group in the index of `factors`."""
    df = components.merge(factors.rename("value").reset_index(), on=factors.index.names)
    return df.assign(attribute=attribute, operation="scale", topic=topic)[
        ADJUSTMENT_COLUMNS
    ]


def add_adjustments(
    component: str, name: str, template: str, values: dict, topic: str
) -> pd.DataFrame:
    """Return the adjustments that add `name` as a copy of `template` and set its `values`."""
    rows = [(component, name, "template", "add_component", template, topic)]
    rows += [
        (component, name, attr, "set", value, topic) for attr, value in values.items()
    ]
    return pd.DataFrame(rows, columns=ADJUSTMENT_COLUMNS)


def node_bus(n: pypsa.Network, location: str, carrier: str) -> str | None:
    """Return the bus of `carrier` at `location`, or None if there is no unique one."""
    buses = n.buses.index[
        (n.buses["location"] == location) & (n.buses["carrier"] == carrier)
    ]
    return buses[0] if len(buses) == 1 else None


def map_components(n: pypsa.Network, mapping: pd.DataFrame) -> pd.DataFrame:
    """
    Map the components of the network to MM technologies.

    Parameters
    ----------
    n : pypsa.Network
        Simplified SB network.
    mapping : pd.DataFrame
        Mapping with the columns `component`, `carrier`, `bus_carrier` (carrier of the input
        bus, empty for any), `port` (`bus`, `bus0` or `bus1`, whose location is the node),
        `side` (`input` for `p_nom`, `output` for `p_nom` x `efficiency`), `sheet` and
        `technology`.

    Returns
    -------
    pd.DataFrame
        One row per mapped component with `component`, `name`, `node` (location of the bus
        at `port`), `sheet`, `technology`, `p_nom`, `efficiency` and `capacity` (`p_nom`,
        times the efficiency on the `output` side).
    """
    frames = []
    for (component, port, side), rows in mapping.groupby(["component", "port", "side"]):
        static = n.components[component].static.rename_axis("name").reset_index()
        static["bus_carrier"] = static["bus0" if component == "Link" else "bus"].map(
            n.buses.carrier
        )
        if component != "Link":
            static["efficiency"] = 1.0
        any_bus = rows["bus_carrier"].isna()
        df = pd.concat(
            [
                static.merge(rows[any_bus].drop(columns="bus_carrier"), on="carrier"),
                static.merge(rows[~any_bus], on=["carrier", "bus_carrier"]),
            ]
        )
        efficiency = df["efficiency"] if side == "output" else 1.0
        df["node"] = df[port].map(n.buses.location)
        df["capacity"] = df["p_nom"] * efficiency
        frames.append(df)
    columns = [
        "component",
        "name",
        "carrier",
        "node",
        "sheet",
        "technology",
        "p_nom",
        "efficiency",
    ]
    components = pd.concat(frames, ignore_index=True)[[*columns, "capacity"]]
    duplicated = components.duplicated(["component", "name"])
    if duplicated.any():
        raise ValueError(
            f"Components mapped to several MM technologies: {components.loc[duplicated, 'name'].tolist()}"
        )
    return components


def capacity_table(
    components: pd.DataFrame, mm: pd.DataFrame, mapping: pd.DataFrame
) -> pd.DataFrame:
    """Return SB and MM capacities per sheet, node and mapped technology."""
    technologies = pd.MultiIndex.from_frame(
        mapping[["sheet", "technology"]].drop_duplicates()
    )
    sb = components.groupby(["sheet", "node", "technology"])["capacity"].sum()
    mm_capacity = pd.concat(
        {s: mm_values(mm, s, "Installed Capacities") for s in technologies.unique(0)},
        names=["sheet"],
    )
    mm_capacity = mm_capacity[mm_capacity.index.droplevel("node").isin(technologies)]
    return compare(sb, mm_capacity)


def biofuel_families(mm: pd.DataFrame) -> dict[str, list[str]]:
    """Return per node the lower-case fuel prefixes (e.g. `hard coal`) that the MM converts to biofuel capacity."""
    capacity = mm_values(mm, "power", "Installed Capacities")
    capacity = capacity[capacity > 0].reset_index()
    biofuel = capacity[capacity["technology"].str.endswith(BIOFUEL_SUFFIX)]
    families = biofuel["technology"].str.removesuffix(BIOFUEL_SUFFIX).str.lower()
    return families.groupby(biofuel["node"]).agg(list).to_dict()


def compare_capacities(
    components: pd.DataFrame,
    table: pd.DataFrame,
    mm: pd.DataFrame,
    relative_tolerance: float,
    absolute_tolerance: float,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Compare the installed capacities per sheet, node and technology.

    Returns
    -------
    tuple[pd.DataFrame, pd.DataFrame]
        Comparison and `p_nom` adjustments.
    """
    df = table[exceeds(table, relative_tolerance, absolute_tolerance)].reset_index()
    nodes = {sheet: mm_nodes(mm, sheet) for sheet in df["sheet"].unique()}
    in_mm = pd.Series(
        [node in nodes[sheet] for sheet, node in zip(df["sheet"], df["node"])],
        index=df.index,
        dtype=bool,
    )
    biofuel = biofuel_families(mm)
    converted = pd.Series(
        [
            any(t.lower().startswith(f) for f in biofuel.get(node, []))
            for node, t in zip(df["node"], df["technology"])
        ],
        index=df.index,
        dtype=bool,
    )
    df["applied"] = in_mm & df["sb"].gt(0) & ~converted
    df["reason"] = np.select(
        [~in_mm, converted, ~df["applied"]],
        [
            "node not in the MM",
            "MM books part of this fuel's capacity as biofuel",
            NO_SB_CAPACITY,
        ],
        "scale p_nom by MM / SB",
    )
    df["unit"] = np.where(df["sheet"] == "hydrogen", "MWH2", "MW")

    applied = df[df["applied"]].set_index(["sheet", "node", "technology"])
    adjustments = scale_adjustments(
        components[components["p_nom"].gt(0)],
        applied["mm"] / applied["sb"],
        "p_nom",
        "capacities",
    )
    columns = ["sheet", "node", "technology", "unit", *COMPARISON, *DECISION]
    return by_difference(df)[columns], adjustments


def stranded_dedicated_res(
    n: pypsa.Network, node: str, carriers: pd.Series
) -> pd.DataFrame:
    """Return the dedicated RES generators at `node` of the grid `carriers` whose bus feeds no link."""
    generators = n.generators[n.generators["carrier"].str.contains(DEDICATED_RES)]
    generators = generators[
        generators["bus"].map(n.buses.location).eq(node)
        & generators["carrier"].str.replace(DEDICATED_RES, "").isin(carriers)
        & ~generators["bus"].isin(n.links.loc[n.links["p_nom"].gt(0), "bus0"])
    ]
    return generators


def clone_template(
    n: pypsa.Network, candidates: pd.DataFrame, node: str
) -> pd.Series | None:
    """
    Return the template among `candidates`: at the node, else in its country, else the nearest one.

    Ties are broken by distance between the nodes and then by the larger `p_nom`.
    """
    if candidates.empty:
        return None
    coordinates = n.buses.groupby("location")[["x", "y"]].first()
    distance = np.hypot(
        *(
            coordinates.loc[candidates["node"], axis].values
            - coordinates.at[node, axis]
            for axis in ["x", "y"]
        )
    )
    country = node_country(pd.Index([node]))[0]
    ranked = candidates.assign(
        tier=np.select(
            [
                candidates["node"].eq(node),
                node_country(candidates["node"]) == country,
            ],
            [0, 1],
            2,
        ),
        distance=distance,
    )
    return ranked.sort_values(
        ["tier", "distance", "p_nom"], ascending=[True, True, False]
    ).iloc[0]


def clone_buses(
    n: pypsa.Network, template: pd.Series, node: str, port: str, mm: pd.DataFrame
) -> dict[str, str] | None:
    """
    Return the buses of a copy of `template` at `node`.

    The bus at the mapped `port` and buses at the location of the template node are taken at
    `node` with the same carrier. Other buses are the unique bus of the same carrier located at
    an MM node of the country of `node`. Returns None if a bus is not unique.
    """
    component = n.components[template["component"]].static
    ports = [p for p in ["bus", "bus0", "bus1"] if p in component]
    country = node_country(pd.Index([node]))[0]
    mm_locations = n.buses["location"].isin(mm["node"])
    buses = {}
    for p in ports:
        bus = component.at[template["name"], p]
        carrier = n.buses.at[bus, "carrier"]
        if p == port or n.buses.at[bus, "location"] == template["node"]:
            buses[p] = node_bus(n, node, carrier)
        else:
            candidates = n.buses.index[
                (n.buses["carrier"] == carrier)
                & mm_locations
                & (node_country(n.buses["location"]) == country)
            ]
            buses[p] = candidates[0] if len(candidates) == 1 else None
    return None if None in buses.values() else buses


def add_missing_capacities(
    n: pypsa.Network,
    components: pd.DataFrame,
    mapping: pd.DataFrame,
    capacities: pd.DataFrame,
    mm: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Add the MM capacity of technologies that the SB lacks at a node.

    Stranded dedicated RES generators of the technology at the node (on a bus without links)
    are moved to the node's grid bus and scaled to the MM capacity. Otherwise a copy of a
    mapped component is added with the MM capacity, see `clone_template` and `clone_buses`.
    Report only if the SB network has no carrier of the technology, the MM capacity is idle
    (no annual generation or consumption) or the buses of the copy are not unique.

    Returns
    -------
    tuple[pd.DataFrame, pd.DataFrame]
        Capacities with updated decisions and the adjustments.
    """
    activity = pd.concat(
        {
            sheet: mm_values(mm, sheet, "Annual generation").abs()
            for sheet in mapping["sheet"].unique()
        },
        names=["sheet"],
    )
    candidates = components[components["p_nom"].gt(0)]
    generators = candidates["component"].eq("Generator")
    profiles = n.get_switchable_as_dense(
        "Generator", "p_max_pu", inds=candidates.loc[generators, "name"]
    )
    candidates = candidates[~generators | candidates["name"].map(profiles.mean()).gt(0)]
    frames = []
    for i, row in capacities[capacities["reason"].eq(NO_SB_CAPACITY)].iterrows():
        rules = mapping[
            (mapping["sheet"] == row["sheet"])
            & (mapping["technology"] == row["technology"])
        ]
        if not rules["carrier"].isin(n.carriers.index).any():
            capacities.at[i, "reason"] = "carrier missing in the SB network"
            continue
        key = (row["sheet"], row["node"], row["technology"])
        if activity.get(key, 0.0) <= 0:
            capacities.at[i, "reason"] = "MM capacity is idle"
            continue
        stranded = stranded_dedicated_res(n, row["node"], rules["carrier"])
        if not stranded.empty:
            frames.append(
                pd.concat(
                    [
                        pd.DataFrame(
                            {
                                "component": "Generator",
                                "name": stranded.index,
                                "attribute": attribute,
                                "operation": operation,
                                "value": value,
                                "topic": "capacities",
                            }
                        )
                        for attribute, operation, value in [
                            ("bus", "set", node_bus(n, row["node"], "AC")),
                            (
                                "carrier",
                                "set",
                                stranded["carrier"]
                                .str.replace(DEDICATED_RES, "")
                                .values,
                            ),
                            ("p_nom", "scale", row["mm"] / stranded["p_nom"].sum()),
                        ]
                    ]
                )
            )
            capacities.loc[i, ["applied", "reason"]] = [
                True,
                "move stranded dedicated RES generators to the grid bus",
            ]
            continue
        template = clone_template(
            n,
            candidates[
                (candidates["sheet"] == row["sheet"])
                & (candidates["technology"] == row["technology"])
            ],
            row["node"],
        )
        if template is None:
            capacities.at[i, "reason"] = "no SB component of the technology to copy"
            continue
        rule = rules[rules["carrier"] == template["carrier"]].iloc[0]
        buses = clone_buses(n, template, row["node"], rule["port"], mm)
        if buses is None:
            capacities.at[i, "reason"] = "no unique bus for a copy of the technology"
            continue
        efficiency = template["efficiency"] if rule["side"] == "output" else 1.0
        name = f"{row['node']} {template['carrier']} market model"
        frames.append(
            add_adjustments(
                template["component"],
                name,
                template["name"],
                {**buses, "p_nom": row["mm"] / efficiency},
                "capacities",
            )
        )
        capacities.loc[i, ["applied", "reason"]] = [
            True,
            f"add a copy of {template['name']}",
        ]
    adjustments = pd.concat(frames, ignore_index=True) if frames else None
    return capacities, pd.DataFrame(adjustments, columns=ADJUSTMENT_COLUMNS)


def compare_technologies(
    table: pd.DataFrame,
    mm: pd.DataFrame,
    mapping: pd.DataFrame,
    absolute_tolerance: float,
) -> pd.DataFrame:
    """Return the technologies per node with capacity in only one of SB and MM, and the MM technologies without mapping."""
    present = table[["sb", "mm"]].gt(absolute_tolerance)
    single = table[present["sb"] != present["mm"]].reset_index()
    single["reason"] = np.where(single["sb"] > 0, "only in SB", "only in MM")

    mapped = pd.MultiIndex.from_frame(mapping[["sheet", "technology"]])
    capacities = mm[mm["output"].str.startswith("Installed Capacities")]
    unmapped = capacities[
        ~pd.MultiIndex.from_frame(capacities[["sheet", "technology"]]).isin(mapped)
        & ~capacities["technology"].isin(CHECKED_TECHNOLOGIES)
        & capacities["value"].gt(absolute_tolerance)
    ]
    unmapped = unmapped.rename(columns={"value": "mm"}).assign(
        sb=0.0,
        reason=np.where(
            unmapped["technology"].str.endswith(BIOFUEL_SUFFIX),
            "MM biofuel conversion of SB fossil capacity",
            "MM technology without SB mapping",
        ),
    )
    df = pd.concat([single, unmapped], ignore_index=True)
    df["applied"] = False
    return df[["sheet", "node", "technology", "sb", "mm", *DECISION]]


def balance(n: pypsa.Network, bus_carrier: str) -> pd.DataFrame:
    """Return the annual energy balance (MWh over the MM hours) per node and carrier, positive for supply."""
    df = n.statistics.energy_balance(
        groupby=["bus", "carrier"], bus_carrier=bus_carrier, nice_names=False
    )
    df = df.groupby(["bus", "carrier"]).sum().rename("value").reset_index()
    df["node"] = df["bus"].map(n.buses.location)
    hours = n.snapshot_weightings.generators.sum()
    table = df.pivot_table(
        index="node", columns="carrier", values="value", aggfunc="sum", fill_value=0.0
    )
    return table * MM_HOURS / hours


def withdrawal(table: pd.DataFrame, carriers: list[str]) -> pd.Series:
    """Return the withdrawal of `carriers` per node from an energy balance table."""
    return -table.reindex(columns=carriers, fill_value=0.0).sum(axis=1)


def compare_carrier_demand(
    n: pypsa.Network, mm: pd.DataFrame, demand: Demand, relative_tolerance: float
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Compare the annual native demand of one carrier per node.

    The SB native demand is the exogenous load plus the dispatched demand that the MM counts
    as native demand. A difference is applied to the exogenous loads, by scaling them or, at
    nodes without one, by adding a copy of the largest exogenous load of the same country
    (else the largest) scaled to the MM demand. If the dispatched demand is a dispatch result
    (`report_dispatched`), nodes with dispatched demand are reported only.

    Returns
    -------
    tuple[pd.DataFrame, pd.DataFrame]
        Comparison and adjustments of the exogenous loads.
    """
    table = balance(n, demand.bus_carrier)
    exogenous = withdrawal(table, demand.exogenous)
    dispatched = withdrawal(table, demand.dispatched)
    df = compare(
        exogenous + dispatched, mm_values(mm, demand.sheet, "Native Demand", "") * GWH
    )
    df = df[exceeds(df, relative_tolerance)].rename_axis("node")
    has_load = exogenous.reindex(df.index, fill_value=0.0).gt(0)
    blocked = (
        dispatched.reindex(df.index, fill_value=0.0).gt(0) & demand.report_dispatched
    )
    df["applied"] = df["mm"].gt(0) & ~blocked
    df["reason"] = np.select(
        [blocked, ~df["applied"], has_load],
        [
            "report only: SB demand includes dispatch results",
            "MM has no demand at the node",
            "scale exogenous loads",
        ],
        "add an exogenous load",
    )

    loads = n.loads[n.loads["carrier"].isin(demand.exogenous)]
    loads = pd.DataFrame(
        {
            "component": "Load",
            "name": loads.index,
            "node": loads["bus"].map(n.buses.location).values,
        }
    )
    scaled = df.index[df["applied"] & has_load]
    factors = (exogenous[scaled] + df.loc[scaled, "difference"]) / exogenous[scaled]
    adjustments = [scale_adjustments(loads, factors, "p_set", "demand")]
    annual = energy(n, n.get_switchable_as_dense("Load", "p_set", inds=loads["name"]))
    loads["energy"] = loads["name"].map(annual)
    for node, row in df[df["applied"] & ~has_load].iterrows():
        country = node_country(pd.Index([node]))[0]
        candidates = loads.assign(
            same_country=node_country(loads["node"]) == country
        ).sort_values(["same_country", "energy"], ascending=False)
        template = candidates.iloc[0]
        name = f"{node} {demand.carrier} market model"
        bus = node_bus(n, node, demand.bus_carrier)
        adjustments += [
            add_adjustments("Load", name, template["name"], {"bus": bus}, "demand"),
            pd.DataFrame(
                [
                    (
                        "Load",
                        name,
                        "p_set",
                        "scale",
                        row["mm"] / template["energy"],
                        "demand",
                    )
                ],
                columns=ADJUSTMENT_COLUMNS,
            ),
        ]
        df.at[node, "reason"] = f"add a copy of {template['name']}"
    return df, pd.concat(adjustments, ignore_index=True)


def compare_demand(
    n: pypsa.Network, mm: pd.DataFrame, relative_tolerance: float
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Compare the annual native demand per node of all carriers in `DEMANDS`."""
    results = [
        compare_carrier_demand(n, mm, demand, relative_tolerance) for demand in DEMANDS
    ]
    df = pd.concat(
        {demand.carrier: df for demand, (df, _) in zip(DEMANDS, results)},
        names=["carrier"],
    )
    df = by_difference(df.reset_index()).assign(unit="MWh")
    adjustments = pd.concat([adj for _, adj in results], ignore_index=True)
    return df[["carrier", "node", "unit", *COMPARISON, *DECISION]], adjustments


def clipped_capacity_factor(
    p_max_pu: pd.DataFrame, shares: pd.Series, weights: pd.Series, factor: float
) -> float:
    """Return the capacity factor of the profiles scaled by `factor` and clipped at 1."""
    profile = p_max_pu.mul(factor).clip(upper=1.0) @ shares
    return float(profile @ weights)


def profile_scaling(
    p_max_pu: pd.DataFrame, shares: pd.Series, weights: pd.Series, target: float
) -> float:
    """
    Return the factor that scales the profiles, clipped at 1, to the capacity factor `target`.

    Parameters
    ----------
    p_max_pu : pd.DataFrame
        Profiles of the generators.
    shares : pd.Series
        `p_nom` share of each generator.
    weights : pd.Series
        Snapshot weightings normalised to a sum of 1.
    target : float
        Target capacity factor.

    Returns
    -------
    float
        Scaling factor. Its capacity factor falls short of `target` if the clipped profiles
        cannot reach it.
    """
    low, high = 0.0, 1.0
    while clipped_capacity_factor(p_max_pu, shares, weights, high) < target:
        if high > 1e4:
            return high
        low, high = high, 2 * high
    for _ in range(60):
        mid = (low + high) / 2
        if clipped_capacity_factor(p_max_pu, shares, weights, mid) < target:
            low = mid
        else:
            high = mid
    return high


def compare_capacity_factors(
    n: pypsa.Network,
    components: pd.DataFrame,
    mm: pd.DataFrame,
    relative_tolerance: float,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Compare the available-energy capacity factors of profile-driven generators.

    Returns
    -------
    tuple[pd.DataFrame, pd.DataFrame]
        Comparison and `p_max_pu` adjustments (`scale`, or `set` for all-zero profiles).
    """
    generators = components[
        components["technology"].isin(CF_TECHNOLOGIES)
        & components["component"].eq("Generator")
        & components["p_nom"].gt(0)
    ]
    weights = n.snapshot_weightings.generators / n.snapshot_weightings.generators.sum()
    p_max_pu = n.get_switchable_as_dense(
        "Generator", "p_max_pu", inds=generators["name"]
    )
    generators = generators.assign(cf=generators["name"].map(p_max_pu.T @ weights))
    generators["energy"] = generators["cf"] * generators["p_nom"] * MM_HOURS
    grouped = generators.groupby(["node", "technology"])
    sb = grouped[["energy", "p_nom"]].sum()

    capacity = mm_values(mm, "power", "Installed Capacities")
    generation = mm_values(mm, "power", "Annual generation") * GWH
    mm_cf = (generation / (capacity * MM_HOURS)).where(capacity > 0)
    df = compare(
        sb["energy"] / sb["p_nom"] / MM_HOURS, mm_cf.reindex(sb.index)
    ).dropna()
    df = df[exceeds(df, relative_tolerance) & df["mm"].gt(0)]

    rows = []
    for node, technology in df.index:
        group = grouped.get_group((node, technology))
        shares = pd.Series(
            (group["p_nom"] / group["p_nom"].sum()).values, index=group["name"]
        )
        profiles = p_max_pu[group["name"]]
        target = df.at[(node, technology), "mm"]
        if df.at[(node, technology), "sb"] > 0:
            operation = "scale"
            factor = profile_scaling(profiles, shares, weights, target)
            achieved = clipped_capacity_factor(profiles, shares, weights, factor)
        elif technology in CONSTANT_PROFILE_TECHNOLOGIES:
            operation, factor, achieved = "set", target, target
        else:
            operation, factor, achieved = "", np.nan, 0.0
        rows.append((node, technology, operation, factor, achieved))
    result = pd.DataFrame(
        rows, columns=["node", "technology", "operation", "value", "cf_after"]
    ).set_index(["node", "technology"])

    df = df.join(result)
    p_nom = sb["p_nom"].reindex(df.index)
    df["sb_energy"] = sb["energy"].reindex(df.index)
    df["mm_energy"] = generation.reindex(df.index)
    df["shortfall_after"] = (df["mm"] - df["cf_after"]) * p_nom * MM_HOURS
    df["applied"] = df["operation"].ne("")
    df["reason"] = np.select(
        [df["operation"].eq("set"), df["applied"]],
        [
            "all-zero SB profile: set p_max_pu to the MM capacity factor",
            "scale p_max_pu, clipped at 1, to the MM energy",
        ],
        "all-zero SB profile: a constant profile does not fit this technology",
    )
    ratio = df["cf_after"] / df["sb"]
    bound = df.index.get_level_values("technology").map(PLAUSIBLE_CAPACITY_FACTORS)
    df["implausible"] = df["applied"] & (
        df["cf_after"].gt(bound.values)
        | (df["sb"].gt(0) & ~ratio.between(1 / PLAUSIBLE_CHANGE, PLAUSIBLE_CHANGE))
    )
    for (node, technology), row in df[df["implausible"]].iterrows():
        logger.warning(
            f"Implausible capacity factor correction for {technology} at {node}: "
            f"{row['sb']:.3f} -> {row['cf_after']:.3f}"
        )
    applied = df.loc[df["applied"], ["operation", "value"]].reset_index()
    adjustments = generators.merge(applied, on=["node", "technology"])
    adjustments = adjustments.assign(attribute="p_max_pu", topic="capacity_factors")
    columns = [*COMPARISON, "cf_after", "sb_energy", "mm_energy", "shortfall_after"]
    df = by_difference(df.reset_index())
    return (
        df[
            [
                "node",
                "technology",
                *columns,
                "operation",
                "value",
                "implausible",
                *DECISION,
            ]
        ],
        adjustments[ADJUSTMENT_COLUMNS],
    )


def mm_inflows(n: pypsa.Network, mm: pd.DataFrame) -> pd.Series:
    """
    Return the natural inflow of storage hydro per node and technology inferred from the MM.

    The MM books the storage losses on the pump, so reservoir and pondage inflow is their
    generation, and open-loop pumped storage inflow is the turbine generation minus the
    pumped energy times the SB round-trip efficiency of the node (SB mean where it has none).
    """
    generation = mm_values(mm, "power", "Annual generation") * GWH
    technologies = generation.index.get_level_values("technology")
    reservoirs = generation[technologies.isin(["Reservoir", "Pondage"])]

    links = n.links[n.links["carrier"].isin(OPEN_LOOP_LINKS)]
    efficiency = links.groupby(["carrier", links["bus1"].map(n.buses.location)])[
        "efficiency"
    ].mean()
    round_trip = efficiency[OPEN_LOOP_LINKS[0]] * efficiency[OPEN_LOOP_LINKS[1]]
    pump, turbine = OPEN_LOOP
    pumped = generation.xs(pump, level="technology")
    round_trip = round_trip.reindex(pumped.index, fill_value=round_trip.mean())
    open_loop = generation.xs(turbine, level="technology") - pumped * round_trip
    open_loop.index = pd.MultiIndex.from_product(
        [open_loop.index, [turbine]], names=["node", "technology"]
    )
    return pd.concat([reservoirs, open_loop])


def sb_inflows(n: pypsa.Network) -> pd.DataFrame:
    """Return the annual inflow (MWh over the MM hours) of each storage hydro component with node, technology and the attribute that scales it."""
    frames = []
    for component, rows in INFLOWS.groupby("component"):
        static = n.components[component].static
        static = static[static["carrier"].isin(rows["carrier"])]
        if component == "StorageUnit":
            power = n.get_switchable_as_dense(component, "inflow", inds=static.index)
        else:
            power = n.get_switchable_as_dense(component, "p_max_pu", inds=static.index)
            power = power * static["p_nom"]
        df = static[["bus", "carrier"]].assign(energy=energy(n, power))
        frames.append(df.rename_axis("name").reset_index().merge(rows, on="carrier"))
    df = pd.concat(frames, ignore_index=True)
    df["node"] = df["bus"].map(n.buses.location)
    return df[["component", "name", "node", "technology", "attribute", "energy"]]


def compare_inflows(
    n: pypsa.Network, mm: pd.DataFrame, relative_tolerance: float
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Compare the annual natural inflows of storage hydro per node and technology.

    Returns
    -------
    tuple[pd.DataFrame, pd.DataFrame]
        Comparison and adjustments that scale `inflow` (StorageUnit) or `p_nom` (inflow
        Generator).
    """
    components = sb_inflows(n)
    sb = components.groupby(["node", "technology"])["energy"].sum()
    lower = mm_inflows(n, mm)
    spill = mm_values(mm, "power", "Spilled Energy On Hydro Plants", "") * GWH
    upper = lower + spill.reindex(lower.index.get_level_values("node")).values
    df = compare(sb, lower)
    df["mm_upper"] = upper.reindex(df.index).fillna(df["mm"])
    target = df["sb"].clip(lower=df["mm"], upper=df["mm_upper"])
    df["difference"] = target - df["sb"]
    df = df[exceeds(df.assign(mm=target), relative_tolerance)]

    in_mm = df.index.get_level_values("node").isin(mm_nodes(mm, "power"))
    capacity = mm_values(mm, "power", "Installed Capacities").reindex(df.index)
    no_capacity = capacity.fillna(0.0).le(0) | df["mm_upper"].le(0)
    df["applied"] = in_mm & df["sb"].gt(0) & ~no_capacity
    df["reason"] = np.select(
        [~in_mm, no_capacity, ~df["applied"]],
        [
            "node not in the MM",
            "MM has no capacity or inflow of this technology at the node",
            "no SB inflow to scale",
        ],
        "scale the inflow to the nearest MM bound",
    )
    applied = df[df["applied"]]
    factors = (applied["sb"] + applied["difference"]) / applied["sb"]
    adjustments = pd.concat(
        [
            scale_adjustments(group, factors, attribute, "inflows")
            for attribute, group in components.groupby("attribute")
        ],
        ignore_index=True,
    )
    df = by_difference(df.reset_index()).assign(unit="MWh")
    columns = ["node", "technology", "unit", "sb", "mm", "mm_upper", "difference"]
    return df[[*columns, *DECISION]], adjustments


def compare_efficiencies(
    n: pypsa.Network, components: pd.DataFrame, mm: pd.DataFrame, tolerance: float
) -> pd.DataFrame:
    """Return the electrolyser and round-trip efficiencies per country that differ by more than `tolerance`."""
    electrolysers = components[components["technology"] == "Electrolyser (load)"]
    electrolysers = (
        electrolysers.assign(
            country=node_country(electrolysers["node"]),
            output=electrolysers["p_nom"] * electrolysers["efficiency"],
        )
        .groupby("country")[["output", "p_nom"]]
        .sum()
    )
    capacity_h2 = mm_values(
        mm, "hydrogen", "Installed Capacities", "Electrolyser (gen.)"
    )
    capacity_power = mm_values(
        mm, "power", "Installed Capacities", "Electrolyser (load)"
    )
    checks = {
        "electrolyser": compare(
            electrolysers["output"] / electrolysers["p_nom"],
            capacity_h2.groupby(node_country(capacity_h2.index)).sum()
            / capacity_power.groupby(node_country(capacity_power.index)).sum(),
        )
    }

    links = n.links.assign(country=node_country(n.links["bus1"].map(n.buses.location)))
    generation = mm_values(mm, "power", "Annual generation")
    for check, (charge, discharge, mm_charge, mm_discharge) in ROUND_TRIPS.items():
        sb = [
            links[links["carrier"].isin(carriers) & links["p_nom"].gt(0)]
            .groupby("country")
            .apply(lambda g: np.average(g["efficiency"], weights=g["p_nom"]))
            for carriers in (charge, discharge)
        ]
        mm_energy = [
            generation.xs(technology, level="technology")
            for technology in (mm_charge, mm_discharge)
        ]
        mm_energy = [e.groupby(node_country(e.index)).sum() for e in mm_energy]
        checks[check] = compare(
            sb[0] * sb[1], (mm_energy[1] / mm_energy[0]).where(mm_energy[0] > 0)
        )

    df = pd.concat(checks, names=["check", "country"]).dropna()
    df = df[df["sb"].gt(0) & df["mm"].gt(0) & df["difference"].abs().gt(tolerance)]
    df = df.assign(applied=False, reason="report only").reset_index()
    return df[["check", "country", *COMPARISON, *DECISION]]


def compare_import_corridors(
    n: pypsa.Network, mm: pd.DataFrame, absolute_tolerance: float
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Compare the capacity of the H2 import corridors with the MM maximum flow.

    The SB capacity of a corridor is the sum of its H2 pipeline links (e.g. both tranches of an
    ammonia terminal). It is aligned to the MM maximum flow, by scaling the links or, if they
    have no capacity, by setting it evenly. The maximum flow is a lower bound of the MM corridor
    capacity, so these corrections are flagged for the transparency report.

    Returns
    -------
    tuple[pd.DataFrame, pd.DataFrame]
        Comparison and `p_nom` adjustments of the H2 pipeline links.
    """
    crossborder = mm[mm["sheet"] == "crossborder hydrogen"]
    borders = crossborder["node"].str.split("->", expand=True)
    imports = crossborder[~borders[0].str.contains("h2")]
    mm_flow = imports.pivot_table(index="node", columns="output", values="value")
    pipelines = n.links[n.links["carrier"] == "H2 pipeline"]
    links = pd.DataFrame(
        {
            "component": "Link",
            "name": pipelines.index,
            "corridor": (pipelines["bus0"] + "->" + pipelines["bus1"]).values,
        }
    )
    flows = energy(n, n.links_t.p0.reindex(columns=pipelines.index, fill_value=0.0))
    sb = (
        pd.DataFrame({"capacity": pipelines["p_nom"], "energy": flows})
        .groupby(links["corridor"].values)
        .sum()
    )
    df = compare(sb["capacity"], mm_flow["Max [MWH2]"]).rename_axis("corridor")
    df["sb_energy"] = sb["energy"].reindex(df.index).fillna(0.0)
    df["mm_energy"] = mm_flow["Sum [GWhH2]"].reindex(df.index).fillna(0.0) * GWH
    df = df[
        df.index.isin(mm_flow.index) & df["difference"].abs().gt(absolute_tolerance)
    ]
    has_links = df.index.isin(links["corridor"])
    df["applied"] = has_links
    df["transparency_report"] = has_links
    df["reason"] = np.select(
        [~has_links, df["sb"].le(0)],
        ["corridor without SB link", "set the link capacity to the MM maximum flow"],
        "scale the link capacity to the MM maximum flow",
    )

    applied = df[df["applied"]]
    scaled = applied[applied["sb"].gt(0)]
    adjustments = scale_adjustments(
        links, scaled["mm"] / scaled["sb"], "p_nom", "import_corridors"
    )
    unset = links[links["corridor"].isin(applied.index[applied["sb"].le(0)])]
    count = unset.groupby("corridor")["name"].transform("size")
    unset = unset.assign(
        attribute="p_nom",
        operation="set",
        value=unset["corridor"].map(applied["mm"]) / count,
        topic="import_corridors",
    )
    adjustments = pd.concat([adjustments, unset[ADJUSTMENT_COLUMNS]], ignore_index=True)
    df = by_difference(df.reset_index())
    columns = ["corridor", *COMPARISON, "sb_energy", "mm_energy"]
    return df[[*columns, "transparency_report", *DECISION]], adjustments


def build_corrections(
    n: pypsa.Network,
    mm: pd.DataFrame,
    mapping: pd.DataFrame,
    tolerances: dict[str, float],
) -> dict[str, pd.DataFrame]:
    """
    Compare the SB network with the MM results and derive the corrections.

    Parameters
    ----------
    n : pypsa.Network
        Simplified SB network with its dispatch.
    mm : pd.DataFrame
        MM results, see `clean_tyndp_cba_market_outputs`.
    mapping : pd.DataFrame
        Mapping of SB components to MM technologies, see `map_components`.
    tolerances : dict[str, float]
        `absolute` (MW) and relative tolerances for `capacities`, `demand`,
        `capacity_factors`, `inflows` and `efficiencies` (absolute).

    Returns
    -------
    dict[str, pd.DataFrame]
        One table per topic and the applied `adjustments`.
    """
    is_node = mm["sheet"].str.startswith("crossborder") | mm["node"].isin(
        n.buses.location
    )
    mm = mm[is_node]
    components = map_components(n, mapping)
    table = capacity_table(components, mm, mapping)
    capacities, capacity_adjustments = compare_capacities(
        components, table, mm, tolerances["capacities"], tolerances["absolute"]
    )
    demand, demand_adjustments = compare_demand(n, mm, tolerances["demand"])
    capacity_factors, cf_adjustments = compare_capacity_factors(
        n, components, mm, tolerances["capacity_factors"]
    )
    capacities, added = add_missing_capacities(n, components, mapping, capacities, mm)
    inflows, inflow_adjustments = compare_inflows(n, mm, tolerances["inflows"])
    import_corridors, corridor_adjustments = compare_import_corridors(
        n, mm, tolerances["absolute"]
    )
    adjustments = pd.concat(
        [
            capacity_adjustments,
            added,
            demand_adjustments,
            cf_adjustments,
            inflow_adjustments,
            corridor_adjustments,
        ],
        ignore_index=True,
    )
    return {
        "capacities": capacities,
        "demand": demand,
        "capacity_factors": capacity_factors,
        "inflows": inflows,
        "efficiencies": compare_efficiencies(
            n, components, mm, tolerances["efficiencies"]
        ),
        "import_corridors": import_corridors,
        "technologies": compare_technologies(
            table, mm, mapping, tolerances["absolute"]
        ),
        "adjustments": adjustments,
    }


if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake(
            "build_sb_to_cba_corrections",
            run="NT/2040/ws065",
            configfiles=["config/config.tyndp.yaml"],
            horizon="2040",
        )

    configure_logging(snakemake)
    set_scenario_config(snakemake)

    n = pypsa.Network(snakemake.input.network)
    mm = pd.read_csv(snakemake.input.market_outputs, keep_default_na=False)
    mapping = pd.read_csv(snakemake.input.technology_map)

    sheets = build_corrections(n, mm, mapping, snakemake.params.tolerances)
    for topic, df in sheets.items():
        applied = df["applied"].sum() if "applied" in df else len(df)
        logger.info(f"{topic}: {len(df)} rows, {applied} applied")

    with pd.ExcelWriter(snakemake.output.corrections) as writer:
        for topic, df in sheets.items():
            df.to_excel(writer, sheet_name=topic, index=False)
