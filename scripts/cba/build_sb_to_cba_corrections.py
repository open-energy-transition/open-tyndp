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
- `demand`: Annual native demand per node and carrier (MWh), for each demand of
  `data/cba/market_model_demand_map.csv`. Like the MM native demand, the SB native demand is
  the withdrawal of the `exogenous` loads plus the `dispatched` and `dispatch_result` demand
  the MM counts as native: EV charging and hybrid heat pumps for electricity; H2 for power,
  e-fuels and hybrid boilers for H2. A difference is applied to the exogenous loads, by
  scaling them or adding a copy of one at nodes without, see `compare_carrier_demand`. Nodes
  with `dispatch_result` demand are reported only.
- `capacity_factors`: Available-energy capacity factor per node of the generator technologies
  with a `capacity_factor_bound` in the technology map (wind, solar and run-of-river). The MM
  capacity factor is the annual generation (including dumped energy) over installed capacity
  and hours, the SB one the mean `p_max_pu` weighted by `p_nom`. A difference scales
  `p_max_pu` by a factor that, after clipping at 1, matches the MM energy. All-zero SB profiles
  are set to the constant MM capacity factor if the technology has a `constant_profile`,
  otherwise reported only. Corrections to a capacity factor above the
  `capacity_factor_bound` or by more than a factor of 2 are flagged `implausible` and logged
  as warning, but applied.
- `inflows`: Annual natural inflow of storage hydro per node and technology (MWh), of the
  components in `data/cba/market_model_inflow_map.csv`. The MM books the storage losses on the
  pump: inflow is the generation of the technology, minus the energy of its
  `pump_technology` times the SB round-trip efficiency (open-loop pumped storage). The inflow
  ranges up to this value plus the hydro spillage of the node. An SB inflow outside the range
  is scaled to its nearest bound, unless the MM has no capacity or a non-positive inflow of
  the technology at the node.
- `efficiencies`: Electrolyser efficiency (MM H2 over electric capacity) and the `round_trip`
  efficiencies of the technology map (MM annual discharge over charge) per country. Reported
  only.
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
- `data/cba/market_model_technology_map.csv`: Mapping of SB components to MM technologies,
  with their round-trip checks, plausible capacity factor bounds and constant profiles
- `data/cba/market_model_demand_map.csv`: SB carriers of the MM native demand per carrier
- `data/cba/market_model_inflow_map.csv`: SB storage hydro inflow components per MM technology

**Outputs**

- `resources/cba/sb_to_cba_corrections_{horizon}.xlsx`: Comparison per topic and applied
  adjustments
"""

import logging
from dataclasses import dataclass

import numpy as np
import pandas as pd
import pypsa

from scripts._helpers import configure_logging, set_scenario_config

logger = logging.getLogger(__name__)

MM_HOURS = 8736
GWH = 1e3
COMPARISON = ["sb", "mm", "difference"]
DECISION = ["applied", "reason"]
BIOFUEL_SUFFIX = " biofuel"
CHECKED_TECHNOLOGIES = ["Electrolyser (gen.)"]
PLAUSIBLE_CHANGE = 2.0
DEDICATED_RES = "-dres"
NO_SB_CAPACITY = "no SB capacity to scale"
ADJUSTMENT_COLUMNS = ["component", "name", "attribute", "operation", "value", "topic"]

Mask = pd.Series | np.ndarray


@dataclass
class Topic:
    """Comparison table of a topic and its adjustments."""

    table: pd.DataFrame
    adjustments: pd.DataFrame | None = None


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


def by_country(values: pd.Series) -> pd.Series:
    """Return the sum of per-node values per country."""
    return values.groupby(node_country(values.index)).sum()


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


def decide(
    df: pd.DataFrame,
    blocks: list[tuple[Mask, str]],
    default: str,
    variants: list[tuple[Mask, str]] | None = None,
) -> pd.DataFrame:
    """
    Return `df` with the decision columns `applied` and `reason`.

    A row is applied unless one of the masks of `blocks` holds. Its reason is that of the first
    matching mask of `blocks`, then of `variants`, else `default`.
    """
    cases = [*blocks, *(variants or [])]
    masks = [np.asarray(mask, dtype=bool) for mask, _ in cases]
    blocked = np.logical_or.reduce(masks[: len(blocks)])
    reasons = np.select(masks, [reason for _, reason in cases], default)
    return df.assign(applied=~blocked, reason=reasons)


def scale_adjustments(
    components: pd.DataFrame, factors: pd.Series, attribute: str, topic: str
) -> pd.DataFrame:
    """Return `scale` adjustments of `attribute` for the components of each group in the index of `factors`."""
    df = components.merge(factors.rename("value").reset_index(), on=factors.index.names)
    return df.assign(attribute=attribute, operation="scale", topic=topic)[
        ADJUSTMENT_COLUMNS
    ]


def set_adjustments(
    component: str,
    names: pd.Index | list[str],
    values: dict,
    topic: str,
    operation: str = "set",
) -> pd.DataFrame:
    """Return the adjustments that apply `operation` with each attribute and value of `values` to the components `names`."""
    frames = [
        pd.DataFrame(
            {
                "component": component,
                "name": names,
                "attribute": attribute,
                "operation": operation,
                "value": value,
                "topic": topic,
            }
        )
        for attribute, value in values.items()
    ]
    return pd.concat(frames, ignore_index=True)


def add_adjustments(
    component: str, name: str, template: str, values: dict, topic: str
) -> pd.DataFrame:
    """Return the adjustments that add `name` as a copy of `template` and set its `values`."""
    added = set_adjustments(
        component, [name], {"template": template}, topic, "add_component"
    )
    return pd.concat(
        [added, set_adjustments(component, [name], values, topic)], ignore_index=True
    )


def node_bus(n: pypsa.Network, location: str, carrier: str) -> str | None:
    """Return the bus of `carrier` at `location`, or None if there is no unique one."""
    buses = n.buses.index[
        (n.buses["location"] == location) & (n.buses["carrier"] == carrier)
    ]
    return buses[0] if len(buses) == 1 else None


def pick_template(
    candidates: pd.DataFrame,
    node: str,
    size: str,
    coordinates: pd.DataFrame | None = None,
) -> pd.Series | None:
    """
    Return the template for `node` among `candidates`, or None if there is none.

    Candidates at the node come first, then those in its country, then the others. Ties are
    broken by the distance between the nodes if `coordinates` are given, then by the larger
    `size`.
    """
    if candidates.empty:
        return None
    country = node_country(pd.Index([node]))[0]
    tier = np.select(
        [candidates["node"].eq(node), node_country(candidates["node"]) == country],
        [0, 1],
        2,
    )
    ranked = candidates.assign(tier=tier, distance=0.0)
    if coordinates is not None:
        offsets = (
            coordinates.loc[candidates["node"]].values - coordinates.loc[node].values
        )
        ranked["distance"] = np.hypot(offsets[:, 0], offsets[:, 1])
    ranked = ranked.sort_values(
        ["tier", "distance", size], ascending=[True, True, False]
    )
    return ranked.iloc[0]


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
) -> Topic:
    """Compare the installed capacities per sheet, node and technology, with `p_nom` adjustments."""
    df = table[exceeds(table, relative_tolerance, absolute_tolerance)].reset_index()
    nodes = {sheet: mm_nodes(mm, sheet) for sheet in df["sheet"].unique()}
    in_mm = np.array(
        [node in nodes[sheet] for sheet, node in zip(df["sheet"], df["node"])],
        dtype=bool,
    )
    biofuel = biofuel_families(mm)
    converted = [
        any(t.lower().startswith(f) for f in biofuel.get(node, []))
        for node, t in zip(df["node"], df["technology"])
    ]
    blocks = [
        (~in_mm, "node not in the MM"),
        (converted, "MM books part of this fuel's capacity as biofuel"),
        (df["sb"].le(0), NO_SB_CAPACITY),
    ]
    df = decide(df, blocks, "scale p_nom by MM / SB")
    df["unit"] = np.where(df["sheet"] == "hydrogen", "MWH2", "MW")

    applied = df[df["applied"]].set_index(["sheet", "node", "technology"])
    adjustments = scale_adjustments(
        components[components["p_nom"].gt(0)],
        applied["mm"] / applied["sb"],
        "p_nom",
        "capacities",
    )
    columns = ["sheet", "node", "technology", "unit", *COMPARISON, *DECISION]
    return Topic(by_difference(df)[columns], adjustments)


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


def missing_capacity(
    n: pypsa.Network,
    row: pd.Series,
    rules: pd.DataFrame,
    active: bool,
    candidates: pd.DataFrame,
    mm: pd.DataFrame,
) -> tuple[bool, str, pd.DataFrame | None]:
    """
    Return whether and why the MM capacity of a technology that the SB lacks at a node is added, and the adjustments.

    Stranded dedicated RES generators of the technology at the node (on a bus without links)
    are moved to the node's grid bus and scaled to the MM capacity. Otherwise a copy of a
    mapped component among `candidates` is added with the MM capacity, see `pick_template` and
    `clone_buses`.
    """
    node = row["node"]
    if not rules["carrier"].isin(n.carriers.index).any():
        return False, "carrier missing in the SB network", None
    if not active:
        return False, "MM capacity is idle", None
    stranded = stranded_dedicated_res(n, node, rules["carrier"])
    if not stranded.empty:
        carriers = stranded["carrier"].str.replace(DEDICATED_RES, "").values
        moved = {"bus": node_bus(n, node, "AC"), "carrier": carriers}
        scaled = {"p_nom": row["mm"] / stranded["p_nom"].sum()}
        adjustments = [
            set_adjustments("Generator", stranded.index, moved, "capacities"),
            set_adjustments("Generator", stranded.index, scaled, "capacities", "scale"),
        ]
        reason = "move stranded dedicated RES generators to the grid bus"
        return True, reason, pd.concat(adjustments, ignore_index=True)
    coordinates = n.buses.groupby("location")[["x", "y"]].first()
    template = pick_template(candidates, node, "p_nom", coordinates)
    if template is None:
        return False, "no SB component of the technology to copy", None
    rule = rules[rules["carrier"] == template["carrier"]].iloc[0]
    buses = clone_buses(n, template, node, rule["port"], mm)
    if buses is None:
        return False, "no unique bus for a copy of the technology", None
    efficiency = template["efficiency"] if rule["side"] == "output" else 1.0
    name = f"{node} {template['carrier']} market model"
    values = {**buses, "p_nom": row["mm"] / efficiency}
    adjustments = add_adjustments(
        template["component"], name, template["name"], values, "capacities"
    )
    return True, f"add a copy of {template['name']}", adjustments


def add_missing_capacities(
    n: pypsa.Network,
    components: pd.DataFrame,
    mapping: pd.DataFrame,
    capacities: Topic,
    mm: pd.DataFrame,
) -> Topic:
    """
    Decide on the capacities without SB capacity to scale, see `missing_capacity`.

    Report only if the SB network has no carrier of the technology, the MM capacity is idle
    (no annual generation or consumption) or the buses of the copy are not unique.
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
    table = capacities.table.copy()
    frames = [capacities.adjustments]
    for i, row in table[table["reason"].eq(NO_SB_CAPACITY)].iterrows():
        rules = mapping[
            mapping["sheet"].eq(row["sheet"])
            & mapping["technology"].eq(row["technology"])
        ]
        matches = candidates[
            candidates["sheet"].eq(row["sheet"])
            & candidates["technology"].eq(row["technology"])
        ]
        active = activity.get((row["sheet"], row["node"], row["technology"]), 0.0) > 0
        applied, reason, adjustments = missing_capacity(
            n, row, rules, active, matches, mm
        )
        table.loc[i, DECISION] = [applied, reason]
        frames.append(adjustments)
    return Topic(table, pd.concat(frames, ignore_index=True))


def compare_technologies(
    table: pd.DataFrame,
    mm: pd.DataFrame,
    mapping: pd.DataFrame,
    absolute_tolerance: float,
) -> Topic:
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
    return Topic(df[["sheet", "node", "technology", "sb", "mm", *DECISION]])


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


def withdrawal(
    table: pd.DataFrame, carriers: pd.DataFrame, roles: list[str]
) -> pd.Series:
    """Return the withdrawal per node of the `carriers` with one of `roles` from an energy balance table."""
    selected = carriers.loc[carriers["role"].isin(roles), "carrier"]
    return -table.reindex(columns=selected, fill_value=0.0).sum(axis=1)


def compare_carrier_demand(
    n: pypsa.Network,
    mm: pd.DataFrame,
    demand: str,
    carriers: pd.DataFrame,
    relative_tolerance: float,
) -> Topic:
    """
    Compare the annual native demand of one carrier per node.

    The SB native demand is the withdrawal of the `carriers` of all roles. A difference is
    applied to the `exogenous` loads, by scaling them or, at nodes without one, by adding a
    copy of the largest exogenous load of the same country (else the largest) scaled to the MM
    demand. Nodes with `dispatch_result` demand are reported only.
    """
    bus_carrier, sheet = carriers[["bus_carrier", "sheet"]].iloc[0]
    table = balance(n, bus_carrier)
    exogenous = withdrawal(table, carriers, ["exogenous"])
    dispatched = withdrawal(table, carriers, ["dispatched", "dispatch_result"])
    results = withdrawal(table, carriers, ["dispatch_result"])
    mm_demand = mm_values(mm, sheet, "Native Demand", "") * GWH
    df = compare(exogenous + dispatched, mm_demand)
    df = df[exceeds(df, relative_tolerance)].rename_axis("node")
    has_load = exogenous.reindex(df.index, fill_value=0.0).gt(0)
    blocks = [
        (
            results.reindex(df.index, fill_value=0.0).gt(0),
            "report only: SB demand includes dispatch results",
        ),
        (df["mm"].le(0), "MM has no demand at the node"),
    ]
    variants = [(has_load, "scale exogenous loads")]
    df = decide(df, blocks, "add an exogenous load", variants)

    exogenous_carriers = carriers.loc[carriers["role"] == "exogenous", "carrier"]
    loads = n.loads[n.loads["carrier"].isin(exogenous_carriers)]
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
    templates = loads[loads["energy"].gt(0)]
    for node, row in df[df["applied"] & ~has_load].iterrows():
        template = pick_template(templates, node, "energy")
        name = f"{node} {demand} market model"
        bus = {"bus": node_bus(n, node, bus_carrier)}
        scale = {"p_set": row["mm"] / template["energy"]}
        adjustments += [
            add_adjustments("Load", name, template["name"], bus, "demand"),
            set_adjustments("Load", [name], scale, "demand", "scale"),
        ]
        df.at[node, "reason"] = f"add a copy of {template['name']}"
    return Topic(df, pd.concat(adjustments, ignore_index=True))


def compare_demand(
    n: pypsa.Network, mm: pd.DataFrame, demands: pd.DataFrame, relative_tolerance: float
) -> Topic:
    """Compare the annual native demand per node of all demands of the demand map."""
    topics = {
        demand: compare_carrier_demand(n, mm, demand, carriers, relative_tolerance)
        for demand, carriers in demands.groupby("demand", sort=False)
    }
    df = pd.concat({d: topic.table for d, topic in topics.items()}, names=["carrier"])
    df = by_difference(df.reset_index()).assign(unit="MWh")
    adjustments = [topic.adjustments for topic in topics.values()]
    columns = ["carrier", "node", "unit", *COMPARISON, *DECISION]
    return Topic(df[columns], pd.concat(adjustments, ignore_index=True))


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

    The profiles are weighted by the `p_nom` `shares` of the generators and the snapshot
    `weights` (sum of 1). The factor falls short of `target` if the clipped profiles cannot
    reach it.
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


def profile_generators(
    n: pypsa.Network,
    components: pd.DataFrame,
    technologies: pd.Index,
    weights: pd.Series,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return the generators of `technologies` with their annual available `energy`, and their `p_max_pu`."""
    generators = components[
        components["technology"].isin(technologies)
        & components["component"].eq("Generator")
        & components["p_nom"].gt(0)
    ]
    p_max_pu = n.get_switchable_as_dense(
        "Generator", "p_max_pu", inds=generators["name"]
    )
    capacity_factor = generators["name"].map(p_max_pu.T @ weights)
    generators = generators.assign(
        energy=capacity_factor * generators["p_nom"] * MM_HOURS
    )
    return generators, p_max_pu


def capacity_factor_table(
    sb: pd.DataFrame, mm: pd.DataFrame, relative_tolerance: float
) -> pd.DataFrame:
    """Return the SB and MM capacity factors per node and technology that differ, with their annual energies."""
    capacity = mm_values(mm, "power", "Installed Capacities")
    generation = mm_values(mm, "power", "Annual generation") * GWH
    mm_cf = (generation / (capacity * MM_HOURS)).where(capacity > 0)
    sb_cf = sb["energy"] / sb["p_nom"] / MM_HOURS
    df = compare(sb_cf, mm_cf.reindex(sb.index)).dropna()
    df = df[exceeds(df, relative_tolerance) & df["mm"].gt(0)]
    return df.assign(
        sb_energy=sb["energy"].reindex(df.index),
        mm_energy=generation.reindex(df.index),
    )


def profile_correction(
    p_max_pu: pd.DataFrame,
    shares: pd.Series,
    weights: pd.Series,
    sb: float,
    target: float,
    constant: bool,
) -> tuple[str, float, float]:
    """Return the operation and value on `p_max_pu` that correct the capacity factor `sb` to `target`, and the resulting capacity factor."""
    if sb > 0:
        factor = profile_scaling(p_max_pu, shares, weights, target)
        achieved = clipped_capacity_factor(p_max_pu, shares, weights, factor)
        return "scale", factor, achieved
    if constant:
        return "set", target, target
    return "", np.nan, 0.0


def flag_implausible(df: pd.DataFrame, bounds: pd.Series) -> pd.Series:
    """Return and log the applied corrections to a capacity factor above the technology's bound or by more than `PLAUSIBLE_CHANGE`."""
    ratio = df["cf_after"] / df["sb"]
    bound = df.index.get_level_values("technology").map(bounds)
    implausible = df["applied"] & (
        df["cf_after"].gt(bound.values)
        | (df["sb"].gt(0) & ~ratio.between(1 / PLAUSIBLE_CHANGE, PLAUSIBLE_CHANGE))
    )
    for (node, technology), row in df[implausible].iterrows():
        logger.warning(
            f"Implausible capacity factor correction for {technology} at {node}: "
            f"{row['sb']:.3f} -> {row['cf_after']:.3f}"
        )
    return implausible


def compare_capacity_factors(
    n: pypsa.Network,
    components: pd.DataFrame,
    mm: pd.DataFrame,
    mapping: pd.DataFrame,
    relative_tolerance: float,
) -> Topic:
    """Compare the available-energy capacity factors of profile-driven generators, with `p_max_pu` adjustments (`scale`, or `set` for all-zero profiles)."""
    profiles = mapping.dropna(subset="capacity_factor_bound")
    profiles = profiles.drop_duplicates("technology").set_index("technology")
    weights = n.snapshot_weightings.generators / n.snapshot_weightings.generators.sum()
    generators, p_max_pu = profile_generators(n, components, profiles.index, weights)
    grouped = generators.groupby(["node", "technology"])
    sb = grouped[["energy", "p_nom"]].sum()
    df = capacity_factor_table(sb, mm, relative_tolerance)

    rows = []
    for (node, technology), row in df.iterrows():
        group = grouped.get_group((node, technology))
        shares = group["p_nom"] / group["p_nom"].sum()
        shares = pd.Series(shares.values, index=group["name"])
        constant = profiles.at[technology, "constant_profile"]
        correction = profile_correction(
            p_max_pu[group["name"]], shares, weights, row["sb"], row["mm"], constant
        )
        rows.append((node, technology, *correction))
    columns = ["node", "technology", "operation", "value", "cf_after"]
    df = df.join(pd.DataFrame(rows, columns=columns).set_index(columns[:2]))
    p_nom = sb["p_nom"].reindex(df.index)
    df["shortfall_after"] = (df["mm"] - df["cf_after"]) * p_nom * MM_HOURS
    blocks = [
        (
            df["operation"].eq(""),
            "all-zero SB profile: a constant profile does not fit this technology",
        )
    ]
    variants = [
        (
            df["operation"].eq("set"),
            "all-zero SB profile: set p_max_pu to the MM capacity factor",
        )
    ]
    df = decide(df, blocks, "scale p_max_pu, clipped at 1, to the MM energy", variants)
    df["implausible"] = flag_implausible(df, profiles["capacity_factor_bound"])

    applied = df.loc[df["applied"], ["operation", "value"]].reset_index()
    adjustments = generators.merge(applied, on=["node", "technology"])
    adjustments = adjustments.assign(attribute="p_max_pu", topic="capacity_factors")
    energies = ["cf_after", "sb_energy", "mm_energy", "shortfall_after"]
    columns = [*columns[:2], *COMPARISON, *energies, *columns[2:4], "implausible"]
    df = by_difference(df.reset_index())
    return Topic(df[[*columns, *DECISION]], adjustments[ADJUSTMENT_COLUMNS])


def mean_link_efficiency(
    n: pypsa.Network, mapping: pd.DataFrame, technology: str
) -> pd.Series:
    """Return the mean efficiency per node (location of `bus1`) of the links mapped to `technology`."""
    rules = mapping[
        mapping["component"].eq("Link") & mapping["technology"].eq(technology)
    ]
    links = n.links[n.links["carrier"].isin(rules["carrier"])]
    return links.groupby(links["bus1"].map(n.buses.location))["efficiency"].mean()


def mm_inflows(
    n: pypsa.Network, mm: pd.DataFrame, inflows: pd.DataFrame, mapping: pd.DataFrame
) -> pd.Series:
    """
    Return the natural inflow of storage hydro per node and technology inferred from the MM.

    The MM books the storage losses on the pump, so inflow is the generation of the technology,
    minus the energy of its `pump_technology` times the SB round-trip efficiency of the node
    (SB mean where it has none).
    """
    generation = mm_values(mm, "power", "Annual generation") * GWH
    natural = inflows.loc[inflows["pump_technology"].isna(), "technology"]
    frames = [generation[generation.index.get_level_values("technology").isin(natural)]]
    pumped = inflows.dropna(subset="pump_technology").drop_duplicates("technology")
    for turbine, pump in zip(pumped["technology"], pumped["pump_technology"]):
        pump_efficiency = mean_link_efficiency(n, mapping, pump)
        round_trip = pump_efficiency * mean_link_efficiency(n, mapping, turbine)
        pumping = generation.xs(pump, level="technology")
        round_trip = round_trip.reindex(pumping.index, fill_value=round_trip.mean())
        net = generation.xs(turbine, level="technology") - pumping * round_trip
        net.index = pd.MultiIndex.from_product(
            [net.index, [turbine]], names=["node", "technology"]
        )
        frames.append(net)
    return pd.concat(frames)


def sb_inflows(n: pypsa.Network, inflows: pd.DataFrame) -> pd.DataFrame:
    """Return the annual inflow (MWh over the MM hours) of each storage hydro component with node, technology and the attribute that scales it."""
    frames = []
    for component, rows in inflows.groupby("component"):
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
    n: pypsa.Network,
    mm: pd.DataFrame,
    inflows: pd.DataFrame,
    mapping: pd.DataFrame,
    relative_tolerance: float,
) -> Topic:
    """Compare the annual natural inflows of storage hydro per node and technology, with adjustments of the attribute of the inflow map."""
    components = sb_inflows(n, inflows)
    sb = components.groupby(["node", "technology"])["energy"].sum()
    lower = mm_inflows(n, mm, inflows, mapping)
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
    blocks = [
        (~in_mm, "node not in the MM"),
        (no_capacity, "MM has no capacity or inflow of this technology at the node"),
        (df["sb"].le(0), "no SB inflow to scale"),
    ]
    df = decide(df, blocks, "scale the inflow to the nearest MM bound")
    applied = df[df["applied"]]
    factors = (applied["sb"] + applied["difference"]) / applied["sb"]
    adjustments = [
        scale_adjustments(group, factors, attribute, "inflows")
        for attribute, group in components.groupby("attribute")
    ]
    df = by_difference(df.reset_index()).assign(unit="MWh")
    columns = ["node", "technology", "unit", "sb", "mm", "mm_upper", "difference"]
    return Topic(df[[*columns, *DECISION]], pd.concat(adjustments, ignore_index=True))


def weighted_efficiency(links: pd.DataFrame, carriers: pd.Series) -> pd.Series:
    """Return the `p_nom`-weighted efficiency per country of the links of `carriers`."""
    links = links[links["carrier"].isin(carriers) & links["p_nom"].gt(0)]
    return links.groupby("country").apply(
        lambda g: np.average(g["efficiency"], weights=g["p_nom"])
    )


def compare_efficiencies(
    n: pypsa.Network,
    components: pd.DataFrame,
    mm: pd.DataFrame,
    mapping: pd.DataFrame,
    tolerance: float,
) -> Topic:
    """Return the electrolyser and round-trip efficiencies per country that differ by more than `tolerance`."""
    electrolysers = components[components["technology"] == "Electrolyser (load)"]
    electrolysers = electrolysers.assign(
        country=node_country(electrolysers["node"]),
        output=electrolysers["p_nom"] * electrolysers["efficiency"],
    )
    electrolysers = electrolysers.groupby("country")[["output", "p_nom"]].sum()
    capacity_h2 = mm_values(
        mm, "hydrogen", "Installed Capacities", "Electrolyser (gen.)"
    )
    capacity_power = mm_values(
        mm, "power", "Installed Capacities", "Electrolyser (load)"
    )
    checks = {
        "electrolyser": compare(
            electrolysers["output"] / electrolysers["p_nom"],
            by_country(capacity_h2) / by_country(capacity_power),
        )
    }

    links = n.links.assign(country=node_country(n.links["bus1"].map(n.buses.location)))
    generation = mm_values(mm, "power", "Annual generation")
    for check, rows in mapping.dropna(subset="round_trip").groupby("round_trip"):
        charge, discharge = (rows[rows["side"] == side] for side in ("input", "output"))
        sb = [
            weighted_efficiency(links, side["carrier"]) for side in (charge, discharge)
        ]
        mm_charge, mm_discharge = (
            by_country(generation.xs(side["technology"].iloc[0], level="technology"))
            for side in (charge, discharge)
        )
        mm_round_trip = (mm_discharge / mm_charge).where(mm_charge > 0)
        checks[check] = compare(sb[0] * sb[1], mm_round_trip)

    df = pd.concat(checks, names=["check", "country"]).dropna()
    df = df[df["sb"].gt(0) & df["mm"].gt(0) & df["difference"].abs().gt(tolerance)]
    df = df.assign(applied=False, reason="report only").reset_index()
    return Topic(df[["check", "country", *COMPARISON, *DECISION]])


def compare_import_corridors(
    n: pypsa.Network, mm: pd.DataFrame, absolute_tolerance: float
) -> Topic:
    """
    Compare the capacity of the H2 import corridors with the MM maximum flow.

    The SB capacity of a corridor is the sum of its H2 pipeline links (e.g. both tranches of an
    ammonia terminal). It is aligned to the MM maximum flow, by scaling the links or, if they
    have no capacity, by setting it evenly. The maximum flow is a lower bound of the MM corridor
    capacity, so these corrections are flagged for the transparency report.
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
    sb = pd.DataFrame({"capacity": pipelines["p_nom"], "energy": flows})
    sb = sb.groupby(links["corridor"].values).sum()
    df = compare(sb["capacity"], mm_flow["Max [MWH2]"]).rename_axis("corridor")
    df["sb_energy"] = sb["energy"].reindex(df.index).fillna(0.0)
    df["mm_energy"] = mm_flow["Sum [GWhH2]"].reindex(df.index).fillna(0.0) * GWH
    df = df[
        df.index.isin(mm_flow.index) & df["difference"].abs().gt(absolute_tolerance)
    ]
    blocks = [(~df.index.isin(links["corridor"]), "corridor without SB link")]
    variants = [(df["sb"].le(0), "set the link capacity to the MM maximum flow")]
    default = "scale the link capacity to the MM maximum flow"
    df = decide(df, blocks, default, variants)
    df["transparency_report"] = df["applied"]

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
    return Topic(df[[*columns, "transparency_report", *DECISION]], adjustments)


def build_corrections(
    n: pypsa.Network,
    mm: pd.DataFrame,
    mapping: pd.DataFrame,
    demands: pd.DataFrame,
    inflows: pd.DataFrame,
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
        Mapping of SB components to MM technologies, see `map_components`, with the columns
        `round_trip`, `capacity_factor_bound` and `constant_profile`.
    demands : pd.DataFrame
        SB carriers (`carrier`, `role`) of the MM native demand per `demand`, `bus_carrier`
        and MM `sheet`.
    inflows : pd.DataFrame
        SB storage hydro inflow components (`component`, `carrier`, `attribute`) per MM
        `technology`, with its `pump_technology`.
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
    capacities = compare_capacities(
        components, table, mm, tolerances["capacities"], tolerances["absolute"]
    )
    topics = {
        "capacities": add_missing_capacities(n, components, mapping, capacities, mm),
        "demand": compare_demand(n, mm, demands, tolerances["demand"]),
        "capacity_factors": compare_capacity_factors(
            n, components, mm, mapping, tolerances["capacity_factors"]
        ),
        "inflows": compare_inflows(n, mm, inflows, mapping, tolerances["inflows"]),
        "efficiencies": compare_efficiencies(
            n, components, mm, mapping, tolerances["efficiencies"]
        ),
        "import_corridors": compare_import_corridors(n, mm, tolerances["absolute"]),
        "technologies": compare_technologies(
            table, mm, mapping, tolerances["absolute"]
        ),
    }
    adjustments = [topic.adjustments for topic in topics.values()]
    sheets = {name: topic.table for name, topic in topics.items()}
    return sheets | {"adjustments": pd.concat(adjustments, ignore_index=True)}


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
    demands = pd.read_csv(snakemake.input.demand_map)
    inflows = pd.read_csv(snakemake.input.inflow_map)

    sheets = build_corrections(
        n, mm, mapping, demands, inflows, snakemake.params.tolerances
    )
    for topic, df in sheets.items():
        applied = df["applied"].sum() if "applied" in df else len(df)
        logger.info(f"{topic}: {len(df)} rows, {applied} applied")

    with pd.ExcelWriter(snakemake.output.corrections) as writer:
        for topic, df in sheets.items():
            df.to_excel(writer, sheet_name=topic, index=False)
