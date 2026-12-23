# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT

"""
Compare the simplified SB network with the TYNDP 2026 CBA market model (MM) and derive the
corrections that align the CBA reference network with the MM.

The SB inputs of a weather-scenario run correspond to the MM run of the same weather
scenario. Energies are compared over the 8736 hours of the MM: SB energies are rescaled from
the snapshot weightings of the network. Each topic is written to its own sheet, rows within
tolerance are omitted. Rows hold the SB and the MM value, their difference (MM - SB), whether
the correction is applied (`applied`) and why (`reason`).

- `capacities`: Installed capacity per node and MM technology, mapped by the column
  `cba_market_model_technology` of `data/tyndp_technology_map.csv`, see `map_components` (MW,
  the `hydrogen` sheet of the MM in MWH2 except for the electric capacity of the `Share RES`
  and `Dedicated RES` electrolysers). The MM books dedicated RES generators only through their
  electrolysers, so they are not mapped.
  A difference is applied by scaling the `p_nom` of all mapped components of the node and
  technology by MM / SB. It is reported only if the MM books capacity of the same fuel as
  biofuel at the node (e.g. `Hard Coal biofuel`). Technologies that the SB lacks at a node are
  added to the CBA reference network: stranded dedicated RES generators of the node (on a bus
  without links) are moved to the grid bus, otherwise a copy of the nearest mapped component
  is added with the MM capacity. A storage bus of the copy that the node lacks (e.g. `battery`)
  is added as a copy of the template's bus with its stores, scaled to the MM capacity. Added
  capacity is reported only if the MM capacity is idle, the SB has no component of the
  technology or the buses of the copy are not unique.
- `demand`: Hourly native demand per node and carrier, of the SB carriers with a role in the
  column `cba_market_model_demand` of `data/tyndp_technology_map.csv`, on the bus carrier of
  the MM sheet (`AC` for `power`, `H2` for `hydrogen`) that the carrier withdraws from or
  supplies first. `low voltage` buses count as `AC`. Like the MM native demand, the SB native
  demand is the withdrawal of the `exogenous` loads plus the `dispatched` and
  `dispatch_result` demand the MM counts as native: EV charging and hybrid heat pumps for
  electricity, fixed to loads by `simplify_sb_network`; H2 for power, e-fuels and hybrid
  boilers for H2. The target of the loads is the MM hourly native demand scaled to the MM
  annual demand minus the annual withdrawal of the native links. Nodes whose loads deviate
  from the target by more than the tolerance (`hourly_deviation`: sum of hourly absolute
  differences over the target energy, `sb`, `mm` and `difference` are annual MWh) are
  aligned: the largest exogenous load gets the target minus the other loads (e.g. the fixed
  EV charging) as profile, nodes without get a copy of the largest exogenous load of the same
  country (else the largest) with the target. Nodes with `dispatch_result` links (H2 for power,
  e-fuels) are reported only.
- `capacity_factors`: Available-energy capacity factor per node of the profile-driven grid
  generator technologies (wind, solar and run-of-river). The MM capacity factor is the annual
  generation (including dumped energy) over installed capacity and hours, the SB one the mean
  `p_max_pu` weighted by `p_nom`. A difference scales `p_max_pu` by a factor that, after
  clipping at 1, matches the MM energy. All-zero SB profiles are replaced by the MM hourly
  generation per MM capacity, scaled the same way (31 December, missing in the MM, repeats
  30 December). Profiles that correlate below `MIN_PROFILE_CORRELATION` with the MM hourly
  generation (e.g. a different weather year) are replaced the same way. Corrections by more than a factor of 2 are flagged `implausible` and logged as
  warning, but applied.
- `inflows`: Annual natural inflow of open-loop pumped storage per node (MWh), of the
  generators on the storage buses of the mapped turbines and pumps. The MM books the storage
  losses on the pump: inflow is the turbine generation minus the pump energy times the SB
  round-trip efficiency. The inflow ranges up to this value plus the hydro spillage of the
  node. An SB inflow outside the range is scaled to its nearest bound, unless the MM has no
  inflow at the node.
- `import_corridors`: H2 import corridors (MM cross-border flows from supply nodes outside
  the model). The SB link capacity is scaled to the MM maximum flow, a lower bound of the MM
  corridor capacity.
- `h2_pipelines`: Capacity per direction of the H2 pipelines between SB nodes (MWH2). Where the MM
  maximum flow of a direction exceeds the SB capacity, the capacity is raised to this flow. The TYNDP
  2026 H2 reference grid has no capacity from `PLh2` and `DEh2` to `FIh2Al`, but the MM uses these
  pipelines in both directions. Larger SB capacities are kept, as the MM flow is only a lower bound.
- `must_run`: Penalty of the soft PEMMDB must-run per plant (EUR/MWh_e). The MM keeps the PEMMDB
  must-run in practically all hours, while the SB penalty lets plants shed it at low prices. The
  penalty is raised to `cba: market_model_corrections: must_run_penalty`.
- `price_bands`: Other Non-RES price bands of PEMMDB. The SB dispatches them at their offer price
  plus the CO2 cost, the MM at their offer price. The CO2 cost at the SB CO2 price is therefore
  subtracted from the `marginal_cost`, so that the total cost per MWh_e including CO2 is the offer
  price. The emissions and their price at `co2 atmosphere` are unchanged. The MM runs bands with an
  offer price of 0 at their PEMMDB profile in every hour: their availability becomes a soft must-run
  with the penalty of `must_run`.
- `ac_backstop`, `h2_backstop`: MM backstops per node (MW, MWH2). The MM books a capacity of
  `CAPACITY_OFFSET` on top of the installed capacity of `Demand Side Response Explicit` and
  `Steam methane reformer` and dispatches it when the node runs short, at a flat price that
  caps the node price. Each node with a backstop gets its capacity at the highest MM backstop
  price of the nodes: a `DSR backup` generator on its AC bus, a copy of its load shedding
  generator, and an `H2 backup` link to its H2 bus, a copy of an SB SMR link fed by an
  `EU H2 backup` bus and generator (copies of `EU gas`). The H2 backup emits the highest MM SMR
  emission factor of the nodes (CO2 per SMR generation) to `co2 atmosphere`, and the fuel
  price makes up the rest of the MM price at the SB CO2 price, so its cost does not depend on
  the SB methane price.
- `external_exchanges`: Power exchanges of the SB nodes with MM nodes the SB lacks (e.g.
  `CY00->IL00`), per border (MWh). Each is fixed to the MM hourly flow by a load of carrier
  `external exchange` on the AC bus of the SB node, a copy of a load with a `p_set` profile
  (positive for exports).
- `adjustments`: Applied corrections per component (`component`, `name`, `attribute`,
  `operation` (`scale`, `set`, `profile` or `add_component`), `value`, `topic`), read by
  `fix_reference_sb_to_cba`. A `profile` sets the `attribute` time series to the component's
  column of the profiles output.

**Inputs**

- `resources/cba/networks/simple_{horizon}.nc`: Simplified SB network with its dispatch
- `resources/cba/market_outputs_{horizon}.csv`: MM yearly results of the run's weather
  scenario. If empty (no MM run), only an empty `adjustments` sheet is written
- `resources/cba/market_profiles_{horizon}.csv`: MM hourly generation per technology and node,
  MM hourly native demand per node and MM hourly flow per power border
- `data/tyndp_technology_map.csv`: MM technology (`cba_market_model_technology`) and role in
  the MM native demand (`cba_market_model_demand`: `exogenous`, `dispatched` or
  `dispatch_result`) per SB carrier

**Outputs**

- `resources/cba/sb_to_cba_corrections_{horizon}.xlsx`: Comparison per topic and applied
  adjustments
- `resources/cba/sb_to_cba_profiles_{horizon}.csv`: Time series per snapshot of the components
  with a `profile` adjustment
"""

import logging
from dataclasses import dataclass

import numpy as np
import pandas as pd
import pypsa

from scripts._helpers import configure_logging, set_scenario_config
from scripts.cba.clean_tyndp_cba_market_outputs import (
    AC_BACKSTOP_TECHNOLOGY,
    BACKSTOP_CAPACITY,
    BACKSTOP_PRICE,
    DEMAND,
    EXCHANGE_TECHNOLOGY,
    H2_BACKSTOP_TECHNOLOGY,
)

logger = logging.getLogger(__name__)

MM_HOURS = 8736
GWH = 1e3
COMPARISON = ["sb", "mm", "difference"]
DECISION = ["applied", "reason"]
BIOFUEL_SUFFIX = " biofuel"
PLAUSIBLE_CHANGE = 2.0
MAX_PROFILE_SCALING = 1e4
MIN_PROFILE_CORRELATION = 0.9
DEDICATED_RES = "-dres"
NO_SB_CAPACITY = "no SB capacity to scale"
ADJUSTMENT_COLUMNS = ["component", "name", "attribute", "operation", "value", "topic"]
SHEET_BUS_CARRIERS = {"power": "AC", "hydrogen": "H2"}
BUS_CARRIER_ALIASES = {"low voltage": "AC"}
AC_BACKUP_CARRIER = "DSR backup"
H2_BACKUP_CARRIER = "H2 backup"
H2_BACKUP_SUPPLY = f"EU {H2_BACKUP_CARRIER}"
SMR_CARRIERS = ["SMR", "SMR CC"]
PRICE_BAND_CARRIER = "other-non-res"
OFFER_PRICE_PATTERN = r"-(-?[\d.]+)eur-\d{4}$"
GAS_BUS = "EU gas"
CO2_BUS = "co2 atmosphere"
LOAD_SHEDDING_CARRIER = "load"
EXCHANGE_CARRIER = "external exchange"
SHEET_DEMANDS = {"power": "electricity", "hydrogen": "hydrogen"}

Mask = pd.Series | np.ndarray


@dataclass
class Topic:
    """Comparison table of a topic and its adjustments."""

    table: pd.DataFrame
    adjustments: pd.DataFrame


def mm_values(
    mm: pd.DataFrame, sheet: str, output: str, technology: str | None = None
) -> pd.Series:
    """Return the MM values of `sheet` whose output starts with `output`, per node, and per technology if `technology` is not given."""
    df = mm[(mm["sheet"] == sheet) & mm["output"].str.startswith(output)]
    if technology is not None:
        return df[df["technology"] == technology].groupby("node")["value"].sum()
    return df.groupby(["node", "technology"])["value"].sum()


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


def exceeds(df: pd.DataFrame, tolerance: float) -> pd.Series:
    """Return whether the difference exceeds the `tolerance` relative to the larger value."""
    scale = df[["sb", "mm"]].abs().max(axis=1)
    return df["difference"].abs() > tolerance * scale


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


def market_model_map(technology_map: pd.DataFrame, column: str) -> pd.Series:
    """Return the values of `column` of the technology map per SB carrier (`open_tyndp_index`, else `open_tyndp_carrier`)."""
    carriers = technology_map["open_tyndp_index"].fillna(
        technology_map["open_tyndp_carrier"]
    )
    values = technology_map[column].set_axis(carriers).dropna()
    if not values.index.is_unique:
        raise ValueError(
            f"Carriers with several values of {column}: {values.index[values.index.duplicated()].tolist()}"
        )
    return values


def technology_sheets(mm: pd.DataFrame, technologies: pd.Series) -> pd.Series:
    """Return the MM sheet that books the installed capacity of each of `technologies`."""
    capacity = mm[
        mm["sheet"].isin(SHEET_BUS_CARRIERS)
        & mm["output"].str.startswith("Installed Capacities")
    ]
    sheets = capacity.drop_duplicates(["technology", "sheet"]).set_index("technology")
    missing = set(technologies) - set(sheets.index)
    if missing:
        raise ValueError(f"MM technologies without installed capacity: {missing}")
    return sheets["sheet"]


def map_components(
    n: pypsa.Network, technologies: pd.Series, sheets: pd.Series
) -> pd.DataFrame:
    """
    Map the generators, storage units and links of the network to MM technologies.

    A component takes the MM technology of its carrier. Links of a mapped carrier fed from a
    bus of a mapped carrier (electrolysers on SRES and DRES buses) take the technology of that
    bus carrier. The node is the location of the bus of a link whose carrier is that of the
    MM sheet (`AC` for `power`, `H2` for `hydrogen`). The capacity is `p_nom`, times the
    efficiency if the node is at `bus1` of a link that is not fed from electricity.

    Parameters
    ----------
    n : pypsa.Network
        Simplified SB network.
    technologies : pd.Series
        MM technology per SB carrier.
    sheets : pd.Series
        MM sheet per MM technology.

    Returns
    -------
    pd.DataFrame
        One row per mapped component with `component`, `name`, `carrier`, `bus` and `port`
        of the node, `node`, `sheet`, `technology`, `p_nom`, `efficiency` and `capacity`.
    """
    frames = []
    for component in ["Generator", "StorageUnit", "Link"]:
        static = n.components[component].static.rename_axis("name").reset_index()
        static["technology"] = static["carrier"].map(technologies)
        df = static.dropna(subset="technology").assign(component=component)
        if component == "Link":
            fed = df["bus0"].map(n.buses.carrier).map(technologies)
            df["technology"] = fed.fillna(df["technology"])
            df["sheet"] = df["technology"].map(sheets)
            at_bus0 = df["bus0"].map(n.buses.carrier) == df["sheet"].map(
                SHEET_BUS_CARRIERS
            )
            electric = df["bus0"].map(n.buses.unit) == "MWh_el"
            output = ~at_bus0 & ~electric
            df["port"] = np.where(at_bus0, "bus0", "bus1")
            df["bus"] = df["bus0"].where(at_bus0, df["bus1"])
            df["capacity"] = df["p_nom"] * df["efficiency"].where(output, 1.0)
        else:
            df["sheet"] = df["technology"].map(sheets)
            df = df.assign(port="bus", efficiency=1.0, capacity=df["p_nom"])
        df["node"] = df["bus"].map(n.buses.location)
        frames.append(df)
    columns = ["component", "name", "carrier", "bus", "node", "port", "sheet"]
    columns += ["technology", "p_nom", "efficiency", "capacity"]
    return pd.concat(frames, ignore_index=True)[columns]


def capacity_table(
    components: pd.DataFrame, mm: pd.DataFrame, technologies: pd.Series
) -> pd.DataFrame:
    """Return SB and MM capacities per sheet, node and mapped technology."""
    sb = components.groupby(["sheet", "node", "technology"])["capacity"].sum()
    mm_capacity = pd.concat(
        {s: mm_values(mm, s, "Installed Capacities") for s in SHEET_BUS_CARRIERS},
        names=["sheet"],
    )
    mapped = mm_capacity.index.get_level_values("technology").isin(technologies)
    return compare(sb, mm_capacity[mapped])


def biofuel_families(mm: pd.DataFrame) -> dict[str, list[str]]:
    """Return per node the lower-case fuel prefixes (e.g. `hard coal`) that the MM converts to biofuel capacity."""
    capacity = mm_values(mm, "power", "Installed Capacities")
    capacity = capacity[capacity > 0].reset_index()
    biofuel = capacity[capacity["technology"].str.endswith(BIOFUEL_SUFFIX)]
    families = biofuel["technology"].str.removesuffix(BIOFUEL_SUFFIX).str.lower()
    return families.groupby(biofuel["node"]).agg(list).to_dict()


def compare_capacities(
    components: pd.DataFrame,
    mm: pd.DataFrame,
    technologies: pd.Series,
    tolerance: float,
) -> Topic:
    """Compare the installed capacities per sheet, node and technology, with `p_nom` adjustments."""
    table = capacity_table(components, mm, technologies)
    df = table[exceeds(table, tolerance)].reset_index()
    biofuel = biofuel_families(mm)
    converted = [
        any(t.lower().startswith(f) for f in biofuel.get(node, []))
        for node, t in zip(df["node"], df["technology"])
    ]
    blocks = [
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
    return generators[
        generators["bus"].map(n.buses.location).eq(node)
        & generators["carrier"].str.replace(DEDICATED_RES, "").isin(carriers)
        & ~generators["bus"].isin(n.links.loc[n.links["p_nom"].gt(0), "bus0"])
    ]


def nearest(n: pypsa.Network, candidates: pd.DataFrame, node: str) -> pd.Series:
    """Return the candidate closest to `node`, the larger `p_nom` among equally close ones."""
    coordinates = n.buses.groupby("location")[["x", "y"]].first()
    offsets = coordinates.loc[candidates["node"]].values - coordinates.loc[node].values
    ranked = candidates.assign(distance=np.hypot(offsets[:, 0], offsets[:, 1]))
    return ranked.sort_values(["distance", "p_nom"], ascending=[True, False]).iloc[0]


def clone_storage_bus(
    n: pypsa.Network, bus: str, node: str, ratio: float
) -> tuple[str, pd.DataFrame]:
    """Return the name of a copy of `bus` at `node` and the adjustments that add it with copies of its stores, `e_nom` scaled by `ratio`."""
    carrier = n.buses.at[bus, "carrier"]
    name = f"{node} {carrier}"
    grid = n.buses.loc[node_bus(n, node, "AC")]
    values = {
        "location": node,
        "country": grid["country"],
        "x": grid["x"],
        "y": grid["y"],
    }
    frames = [add_adjustments("Bus", name, bus, values, "capacities")]
    for store, e_nom in n.stores.loc[n.stores["bus"] == bus, "e_nom"].items():
        values = {"bus": name, "e_nom": e_nom * ratio}
        store_name = f"{node} {n.stores.at[store, 'carrier']} market model"
        frames.append(add_adjustments("Store", store_name, store, values, "capacities"))
    return name, pd.concat(frames, ignore_index=True)


def clone_buses(
    n: pypsa.Network,
    template: pd.Series,
    node: str,
    mm: pd.DataFrame,
    ratio: float,
    added: dict[tuple[str, str], str],
) -> tuple[dict[str, str] | None, pd.DataFrame | None]:
    """
    Return the buses of a copy of `template` at `node`, and the adjustments that add missing storage buses.

    The bus at the mapped port and buses at the location of the template node are taken at
    `node` with the same carrier. A non-port bus of a carrier that `node` lacks is added once
    with `clone_storage_bus` and recorded in `added`. Other buses are the unique bus of the
    same carrier located at an MM node of the country of `node`. Returns None if a bus is not
    unique.
    """
    component = n.components[template["component"]].static
    ports = [p for p in ["bus", "bus0", "bus1"] if p in component]
    country = node_country(pd.Index([node]))[0]
    mm_locations = n.buses["location"].isin(mm["node"])
    buses = {}
    frames = []
    for p in ports:
        bus = component.at[template["name"], p]
        carrier = n.buses.at[bus, "carrier"]
        local = n.buses.at[bus, "location"] == template["node"]
        at_node = (n.buses["location"] == node) & (n.buses["carrier"] == carrier)
        if p != template["port"] and local and not at_node.any():
            if (node, carrier) not in added:
                added[node, carrier], adjustments = clone_storage_bus(
                    n, bus, node, ratio
                )
                frames.append(adjustments)
            buses[p] = added[node, carrier]
        elif p == template["port"] or local:
            buses[p] = node_bus(n, node, carrier)
        else:
            candidates = n.buses.index[
                (n.buses["carrier"] == carrier)
                & mm_locations
                & (node_country(n.buses["location"]) == country)
            ]
            buses[p] = candidates[0] if len(candidates) == 1 else None
    if None in buses.values():
        return None, None
    return buses, pd.concat(frames, ignore_index=True) if frames else None


def missing_capacity(
    n: pypsa.Network,
    row: pd.Series,
    carriers: pd.Index,
    active: bool,
    candidates: pd.DataFrame,
    mm: pd.DataFrame,
    added: dict[tuple[str, str], str],
) -> tuple[bool, str, pd.DataFrame | None]:
    """
    Return whether and why the MM capacity of a technology that the SB lacks at a node is added, and the adjustments.

    Stranded dedicated RES generators of the technology at the node (on a bus without links)
    are moved to the node's grid bus and scaled to the MM capacity. Otherwise a copy of the
    nearest of `candidates` is added with the MM capacity, see `clone_buses`.
    """
    node = row["node"]
    if not active:
        return False, "MM capacity is idle", None
    stranded = stranded_dedicated_res(n, node, carriers)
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
    if candidates.empty:
        return False, "no SB component of the technology to copy", None
    template = nearest(n, candidates, node)
    ratio = row["mm"] / template["capacity"]
    buses, storage = clone_buses(n, template, node, mm, ratio, added)
    if buses is None:
        return False, "no unique bus for a copy of the technology", None
    name = f"{node} {template['carrier']} market model"
    values = {**buses, "p_nom": ratio * template["p_nom"]}
    adjustments = add_adjustments(
        template["component"], name, template["name"], values, "capacities"
    )
    return (
        True,
        f"add a copy of {template['name']}",
        pd.concat([storage, adjustments], ignore_index=True),
    )


def add_missing_capacities(
    n: pypsa.Network,
    components: pd.DataFrame,
    technologies: pd.Series,
    capacities: Topic,
    mm: pd.DataFrame,
) -> Topic:
    """
    Decide on the capacities without SB capacity to scale, see `missing_capacity`.

    Report only if the MM capacity is idle (no annual generation or consumption), the SB has
    no component of the technology to copy or the buses of the copy are not unique.
    """
    activity = pd.concat(
        {
            sheet: mm_values(mm, sheet, "Annual generation").abs()
            for sheet in SHEET_BUS_CARRIERS
        },
        names=["sheet"],
    )
    candidates = components[components["p_nom"].gt(0)]
    table = capacities.table.copy()
    frames = [capacities.adjustments]
    added = {}
    for i, row in table[table["reason"].eq(NO_SB_CAPACITY)].iterrows():
        carriers = technologies.index[technologies == row["technology"]]
        matches = candidates[
            candidates["sheet"].eq(row["sheet"])
            & candidates["technology"].eq(row["technology"])
        ]
        active = activity.get((row["sheet"], row["node"], row["technology"]), 0.0) > 0
        applied, reason, adjustments = missing_capacity(
            n, row, carriers, active, matches, mm, added
        )
        table.loc[i, DECISION] = [applied, reason]
        frames.append(adjustments)
    return Topic(table, pd.concat(frames, ignore_index=True))


def link_balance(n: pypsa.Network, bus_carrier: str) -> pd.DataFrame:
    """Return the annual energy balance of the links (MWh over the MM hours) per node and carrier on `bus_carrier` and its aliases, positive for supply."""
    aliases = [
        alias
        for alias, target in BUS_CARRIER_ALIASES.items()
        if target == bus_carrier and alias in n.buses["carrier"].values
    ]
    df = n.statistics.energy_balance(
        components=["Link"],
        groupby=["bus", "carrier"],
        bus_carrier=[bus_carrier, *aliases],
        nice_names=False,
    )
    df = df.groupby(["bus", "carrier"]).sum().rename("value").reset_index()
    df["node"] = df["bus"].map(n.buses.location)
    hours = n.snapshot_weightings.generators.sum()
    table = df.pivot_table(
        index="node", columns="carrier", values="value", aggfunc="sum", fill_value=0.0
    )
    return table * MM_HOURS / hours


def withdrawal(table: pd.DataFrame, carriers: pd.Series, roles: list[str]) -> pd.Series:
    """Return the withdrawal per node of the `carriers` with one of `roles` from an energy balance table."""
    selected = carriers.index[carriers.isin(roles)]
    return -table.reindex(columns=selected, fill_value=0.0).sum(axis=1)


def demand_bus_carriers(n: pypsa.Network) -> pd.Series:
    """Return per load and link carrier the carrier of its first bus that is the bus carrier of an MM sheet."""
    ports = pd.concat(
        [n.loads[["carrier", "bus"]], n.links[["carrier", "bus0", "bus1"]]]
    )
    carriers = ports.drop(columns="carrier").apply(
        lambda bus: bus.map(n.buses.carrier).replace(BUS_CARRIER_ALIASES)
    )
    sheet_carriers = carriers.where(carriers.isin(SHEET_BUS_CARRIERS.values()))
    first = sheet_carriers.bfill(axis=1).iloc[:, 0]
    return first.groupby(ports["carrier"]).first()


def largest_in_country(loads: pd.DataFrame, node: str) -> pd.Series:
    """Return the load with the largest `energy` in the country of `node`, else the largest."""
    country = node_country(loads["node"]) == node_country(pd.Index([node]))[0]
    pool = loads[country] if country.any() else loads
    return pool.loc[pool["energy"].idxmax()]


def mm_demand_profiles(
    n: pypsa.Network, hourly: pd.DataFrame, nodes: pd.Index
) -> pd.DataFrame:
    """Return the MM hourly native demand per node on the snapshots, zero at nodes without."""
    demand = hourly[DEMAND].reindex(columns=nodes, fill_value=0.0)
    return pd.concat(
        {node: mm_profile(demand[node], 1.0, n.snapshots).iloc[:, 0] for node in nodes},
        axis=1,
    )


def compare_carrier_demand(
    n: pypsa.Network,
    mm: pd.DataFrame,
    hourly: pd.DataFrame,
    sheet: str,
    carriers: pd.Series,
    tolerance: float,
) -> tuple[Topic, pd.DataFrame]:
    """
    Compare the hourly native demand of the bus carrier of an MM sheet per node.

    The SB native demand is the withdrawal of the loads and links of the `carriers` of all
    roles. The target of the loads of a node is the MM hourly native demand, scaled to the MM
    annual demand minus the annual withdrawal of the links. If the loads deviate from the
    target by more than `tolerance` (sum of hourly absolute differences relative to the target
    energy), the largest `exogenous` load of the node gets the target minus the other loads as
    profile, or, at nodes without one, a copy of `largest_in_country` gets it. Nodes with
    `dispatch_result` links are reported only.
    """
    bus_carrier = SHEET_BUS_CARRIERS[sheet]
    table = link_balance(n, bus_carrier)
    links = withdrawal(table, carriers, ["dispatched", "dispatch_result"])
    results = withdrawal(table, carriers, ["dispatch_result"])
    mm_demand = mm_values(mm, sheet, "Native Demand", "") * GWH

    native = n.loads.index[n.loads["carrier"].isin(carriers.index)]
    p_set = n.get_switchable_as_dense("Load", "p_set", inds=native)
    loads = pd.DataFrame(
        {
            "node": n.loads.loc[native, "bus"].map(n.buses.location),
            "energy": energy(n, p_set),
            "exogenous": n.loads.loc[native, "carrier"].map(carriers).eq("exogenous"),
        }
    ).rename_axis("name")
    sb_profiles = p_set.T.groupby(loads["node"]).sum().T

    df = compare(energy(n, sb_profiles) + links, mm_demand)
    nodes = df.index
    profiles = mm_demand_profiles(n, hourly, nodes)
    load_target = df["mm"] - links.reindex(nodes, fill_value=0.0)
    targets = profiles.div(energy(n, profiles)).mul(load_target).fillna(0.0)
    deviation = targets.sub(sb_profiles.reindex(columns=nodes, fill_value=0.0)).abs()
    df["hourly_deviation"] = energy(n, deviation) / load_target.abs()
    df = df[df["hourly_deviation"] > tolerance].rename_axis("node")

    exogenous = loads[loads["exogenous"]]
    has_load = df.index.isin(exogenous["node"])
    blocks = [
        (
            results.reindex(df.index, fill_value=0.0).gt(0),
            "report only: SB demand includes dispatch results",
        ),
        (
            load_target[df.index].lt(0),
            "report only: SB dispatched demand exceeds MM demand",
        ),
    ]
    variants = [(has_load, "set the largest exogenous load to the MM hourly profile")]
    df = decide(df, blocks, "add an exogenous load", variants)

    adjustments = [pd.DataFrame(columns=ADJUSTMENT_COLUMNS)]
    columns = {}
    for node in df.index[df["applied"]]:
        others = p_set[loads.index[loads["node"] == node]]
        at_node = exogenous[exogenous["node"] == node]
        if at_node.empty:
            templates = exogenous[exogenous["energy"].gt(0)].reset_index()
            template = largest_in_country(templates, node)
            name = f"{node} {SHEET_DEMANDS[sheet]} market model"
            bus = {"bus": node_bus(n, node, bus_carrier)}
            adjustments.append(
                add_adjustments("Load", name, template["name"], bus, "demand")
            )
            df.at[node, "reason"] = (
                f"add a copy of {template['name']} with the MM hourly profile"
            )
        else:
            name = at_node["energy"].idxmax()
            others = others.drop(columns=name)
        columns[name] = targets[node] - others.sum(axis=1)
    adjustments.append(
        set_adjustments("Load", list(columns), {"p_set": 1.0}, "demand", "profile")
    )
    return Topic(df, pd.concat(adjustments, ignore_index=True)), pd.DataFrame(
        columns, index=n.snapshots
    )


def compare_demand(
    n: pypsa.Network,
    mm: pd.DataFrame,
    hourly: pd.DataFrame,
    roles: pd.Series,
    tolerance: float,
) -> tuple[Topic, pd.DataFrame]:
    """Compare the hourly native demand per node of the bus carrier of each MM sheet, of the SB carriers with a demand role."""
    bus_carriers = demand_bus_carriers(n).reindex(roles.index)
    results = {
        SHEET_DEMANDS[sheet]: compare_carrier_demand(
            n, mm, hourly, sheet, roles[bus_carriers == carrier], tolerance
        )
        for sheet, carrier in SHEET_BUS_CARRIERS.items()
    }
    topics = {d: topic for d, (topic, _) in results.items()}
    df = pd.concat({d: topic.table for d, topic in topics.items()}, names=["carrier"])
    df = by_difference(df.reset_index()).assign(unit="MWh")
    adjustments = [topic.adjustments for topic in topics.values()]
    profiles = pd.concat([p for _, p in results.values()], axis=1)
    columns = ["carrier", "node", "unit", *COMPARISON, "hourly_deviation", *DECISION]
    return Topic(df[columns], pd.concat(adjustments, ignore_index=True)), profiles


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
    `weights` (sum of 1).
    """
    low, high = 0.0, 1.0
    while clipped_capacity_factor(p_max_pu, shares, weights, high) < target:
        if high > MAX_PROFILE_SCALING:
            raise ValueError(f"Clipped profiles cannot reach capacity factor {target}")
        low, high = high, 2 * high
    for _ in range(60):
        mid = (low + high) / 2
        if clipped_capacity_factor(p_max_pu, shares, weights, mid) < target:
            low = mid
        else:
            high = mid
    return high


def mm_profile(
    generation: pd.Series, capacity: float, snapshots: pd.DatetimeIndex
) -> pd.DataFrame:
    """Return the MM hourly `generation` per `capacity` on the `snapshots`, the hours the MM lacks taken from the day before."""
    start = pd.Timestamp(year=snapshots[0].year, month=1, day=1)
    hours = start + pd.to_timedelta(generation.index - 1, unit="h")
    profile = generation.div(capacity).set_axis(hours)
    profile = profile.reindex(snapshots).fillna(profile.shift(freq="D"))
    if profile.isna().any():
        raise ValueError("MM hourly generation does not cover the snapshots")
    return profile.to_frame()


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
    sb: pd.DataFrame, mm: pd.DataFrame, tolerance: float, uncorrelated: pd.Series
) -> pd.DataFrame:
    """Return the SB and MM capacity factors per node and technology that differ or whose profiles are `uncorrelated`, with their annual energies."""
    capacity = mm_values(mm, "power", "Installed Capacities")
    generation = mm_values(mm, "power", "Annual generation") * GWH
    mm_cf = (generation / (capacity * MM_HOURS)).where(capacity > 0)
    sb_cf = sb["energy"] / sb["p_nom"] / MM_HOURS
    df = compare(sb_cf, mm_cf.reindex(sb.index)).dropna()
    uncorrelated = uncorrelated.reindex(df.index, fill_value=False)
    df = df[(exceeds(df, tolerance) | uncorrelated) & df["mm"].gt(0)]
    return df.assign(
        uncorrelated=uncorrelated.reindex(df.index),
        sb_energy=sb["energy"].reindex(df.index),
        mm_energy=generation.reindex(df.index),
    )


def flag_implausible(df: pd.DataFrame) -> pd.Series:
    """Return and log the applied corrections that change a capacity factor by more than `PLAUSIBLE_CHANGE`."""
    ratio = df["mm"] / df["sb"]
    implausible = (
        df["applied"]
        & df["sb"].gt(0)
        & ~ratio.between(1 / PLAUSIBLE_CHANGE, PLAUSIBLE_CHANGE)
    )
    for (node, technology), row in df[implausible].iterrows():
        logger.warning(
            f"Implausible capacity factor correction for {technology} at {node}: "
            f"{row['sb']:.3f} -> {row['mm']:.3f}"
        )
    return implausible


def profile_correlation(
    n: pypsa.Network,
    grouped: pd.core.groupby.DataFrameGroupBy,
    p_max_pu: pd.DataFrame,
    hourly: pd.DataFrame,
) -> pd.Series:
    """Return per node and technology the correlation of the `p_nom` weighted SB profile with the MM hourly generation, on the MM hours."""
    hours = pd.Timestamp(year=n.snapshots[0].year, month=1, day=1) + pd.to_timedelta(
        hourly.index - 1, unit="h"
    )
    correlation = {}
    for key, group in grouped:
        if key not in hourly.columns or group["p_nom"].sum() == 0:
            continue
        sb = p_max_pu[group["name"]] @ group["p_nom"].values
        correlation[key] = sb.reindex(hours).corr(hourly[key].set_axis(hours))
    return pd.Series(correlation, dtype=float)


def compare_capacity_factors(
    n: pypsa.Network,
    components: pd.DataFrame,
    mm: pd.DataFrame,
    hourly: pd.DataFrame,
    tolerance: float,
) -> tuple[Topic, pd.DataFrame]:
    """
    Compare the available-energy capacity factors of profile-driven generators, with `p_max_pu` adjustments.

    Profile-driven technologies are those whose generators all have a `p_max_pu` time series
    and sit on the bus carrier of their MM sheet (the MM books the generation of SRES
    generators to their electrolysers). Profiles are scaled. All-zero profiles are replaced by
    the scaled MM `hourly` generation per MM capacity, returned per generator.
    """
    sheet_carriers = components["sheet"].map(SHEET_BUS_CARRIERS)
    mapped = components[
        components["component"].eq("Generator")
        & components["bus"].map(n.buses.carrier).eq(sheet_carriers)
    ]
    varying = mapped["name"].isin(n.generators_t.p_max_pu.columns)
    profiled = varying.groupby(mapped["technology"]).all()
    weights = n.snapshot_weightings.generators / n.snapshot_weightings.generators.sum()
    generators, p_max_pu = profile_generators(
        n, components, profiled.index[profiled], weights
    )
    grouped = generators.groupby(["node", "technology"])
    sb = grouped[["energy", "p_nom"]].sum()
    hourly = hourly.swaplevel(axis=1)
    correlation = profile_correlation(n, grouped, p_max_pu, hourly)
    uncorrelated = correlation.lt(MIN_PROFILE_CORRELATION)
    df = capacity_factor_table(sb, mm, tolerance, uncorrelated)
    df["correlation"] = correlation.reindex(df.index)

    capacity = mm_values(mm, "power", "Installed Capacities")
    has_hourly = df.index.isin(hourly.columns)
    df["operation"] = np.select(
        [df["uncorrelated"] & has_hourly, df["sb"].gt(0), has_hourly],
        ["profile", "scale", "profile"],
        "",
    )
    df["value"] = np.nan
    profiles = {}
    for node, technology in df.index[df["operation"].ne("")]:
        group = grouped.get_group((node, technology))
        target = df.at[(node, technology), "mm"]
        if df.at[(node, technology), "operation"] == "scale":
            shares = group["p_nom"] / group["p_nom"].sum()
            shares = pd.Series(shares.values, index=group["name"])
            factor = profile_scaling(p_max_pu[group["name"]], shares, weights, target)
        else:
            generation = hourly[(node, technology)]
            profile = mm_profile(generation, capacity[(node, technology)], n.snapshots)
            factor = profile_scaling(
                profile, pd.Series(1.0, profile.columns), weights, target
            )
            clipped = profile.iloc[:, 0].mul(factor).clip(upper=1.0)
            profiles |= dict.fromkeys(group["name"], clipped)
        df.at[(node, technology), "value"] = factor
    blocks = [
        (df["operation"].eq(""), "all-zero SB profile without MM hourly generation")
    ]
    variants = [
        (
            df["operation"].eq("profile") & df["sb"].gt(0),
            f"SB profile correlates below {MIN_PROFILE_CORRELATION} with the MM hourly generation: set p_max_pu to the MM hourly generation per capacity, scaled, clipped at 1, to the MM energy",
        ),
        (
            df["operation"].eq("profile"),
            "all-zero SB profile: set p_max_pu to the MM hourly generation per capacity, scaled, clipped at 1, to the MM energy",
        ),
    ]
    df = decide(df, blocks, "scale p_max_pu, clipped at 1, to the MM energy", variants)
    df["implausible"] = flag_implausible(df)

    applied = df.loc[df["applied"], ["operation", "value"]].reset_index()
    adjustments = generators.merge(applied, on=["node", "technology"])
    adjustments = adjustments.assign(attribute="p_max_pu", topic="capacity_factors")
    columns = ["node", "technology", *COMPARISON, "sb_energy", "mm_energy"]
    columns += ["correlation"]
    columns += ["operation", "value", "implausible", *DECISION]
    df = by_difference(df.reset_index())
    names = adjustments.loc[adjustments["operation"].eq("profile"), "name"]
    profiles = pd.DataFrame({name: profiles[name] for name in names}, index=n.snapshots)
    return Topic(df[columns], adjustments[ADJUSTMENT_COLUMNS]), profiles


def mean_link_efficiency(components: pd.DataFrame, technology: str) -> pd.Series:
    """Return the mean efficiency per node of the links mapped to `technology`."""
    links = components[
        components["component"].eq("Link") & components["technology"].eq(technology)
    ]
    return links.groupby("node")["efficiency"].mean()


def inflow_generators(n: pypsa.Network, components: pd.DataFrame) -> pd.DataFrame:
    """Return the generators on storage buses whose carrier mapped links discharge to (`technology`) and charge from (`pump_technology`) a grid bus."""
    links = components[components["component"].eq("Link")]
    ports = n.links.loc[links["name"], ["bus0", "bus1"]]
    ports = ports.apply(lambda bus: bus.map(n.buses.carrier)).values
    grid = list(SHEET_BUS_CARRIERS.values())
    discharges = np.isin(ports[:, 1], grid)
    charges = np.isin(ports[:, 0], grid)
    turbines = links["technology"][discharges].groupby(ports[discharges, 0]).first()
    pumps = links["technology"][charges].groupby(ports[charges, 1]).first()
    stores = turbines.index.intersection(pumps.index).difference(grid)
    carriers = n.generators["bus"].map(n.buses.carrier)
    generators = n.generators[carriers.isin(stores)]
    return generators.assign(
        technology=carriers.map(turbines), pump_technology=carriers.map(pumps)
    )


def mm_inflow(
    mm: pd.DataFrame, turbine: str, pump: str, components: pd.DataFrame
) -> pd.Series:
    """
    Return the natural inflow of pumped storage per node inferred from the MM.

    The MM books the storage losses on the pump, so inflow is the `turbine` generation minus
    the `pump` energy times the SB round-trip efficiency of the node. The MM does not pump at
    nodes without SB pumps.
    """
    generation = mm_values(mm, "power", "Annual generation") * GWH
    pump_efficiency = mean_link_efficiency(components, pump)
    round_trip = pump_efficiency * mean_link_efficiency(components, turbine)
    pumping = generation.xs(pump, level="technology")
    round_trip = round_trip.reindex(pumping.index, fill_value=0.0)
    return generation.xs(turbine, level="technology") - pumping * round_trip


def compare_inflows(
    n: pypsa.Network,
    mm: pd.DataFrame,
    components: pd.DataFrame,
    tolerance: float,
) -> Topic:
    """Compare the annual natural inflows of open-loop pumped storage per node, with `p_nom` adjustments of the inflow generators."""
    generators = inflow_generators(n, components)
    technologies = generators[["technology", "pump_technology"]].drop_duplicates()
    ((turbine, pump),) = technologies.itertuples(index=False)
    power = n.get_switchable_as_dense("Generator", "p_max_pu", inds=generators.index)
    inflows = pd.DataFrame(
        {
            "component": "Generator",
            "name": generators.index,
            "node": generators["bus"].map(n.buses.location).values,
            "energy": energy(n, power * generators["p_nom"]).values,
        }
    )
    sb = inflows.groupby("node")["energy"].sum()
    lower = mm_inflow(mm, turbine, pump, components)
    spill = mm_values(mm, "power", "Spilled Energy On Hydro Plants", "") * GWH
    df = compare(sb, lower).rename_axis("node")
    upper = (lower + spill.reindex(lower.index)).reindex(df.index)
    df["mm_upper"] = upper.fillna(df["mm"])
    target = df["sb"].clip(lower=df["mm"], upper=df["mm_upper"])
    df["difference"] = target - df["sb"]
    df = df[exceeds(df.assign(mm=target), tolerance)]

    blocks = [(df["mm_upper"].le(0), "MM has no inflow at the node")]
    df = decide(df, blocks, "scale the inflow to the nearest MM bound")
    applied = df[df["applied"]]
    factors = (applied["sb"] + applied["difference"]) / applied["sb"]
    adjustments = scale_adjustments(
        inflows.drop(columns="energy"), factors, "p_nom", "inflows"
    )
    df = by_difference(df.reset_index()).assign(technology=turbine, unit="MWh")
    columns = ["node", "technology", "unit", "sb", "mm", "mm_upper", "difference"]
    return Topic(df[[*columns, *DECISION]], adjustments)


def compare_import_corridors(
    n: pypsa.Network, mm: pd.DataFrame, tolerance: float
) -> Topic:
    """
    Compare the capacity of the H2 import corridors with the MM maximum flow.

    The SB capacity of a corridor is the sum of its H2 pipeline links (e.g. both tranches of an
    ammonia terminal). It is scaled to the MM maximum flow, a lower bound of the MM corridor
    capacity.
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
    df = df[df.index.isin(mm_flow.index) & exceeds(df, tolerance)]
    reason = "scale the link capacity to the MM maximum flow"
    df = df.assign(applied=True, reason=reason)
    adjustments = scale_adjustments(
        links, df["mm"] / df["sb"], "p_nom", "import_corridors"
    )
    df = by_difference(df.reset_index())
    columns = ["corridor", *COMPARISON, "sb_energy", "mm_energy", *DECISION]
    return Topic(df[columns], adjustments)


def compare_h2_pipelines(n: pypsa.Network, mm: pd.DataFrame, tolerance: float) -> Topic:
    """
    Compare the capacity of the H2 pipelines between SB nodes with the MM maximum flow per direction.

    The MM books both directions of a border in one column, with negative flows from `{to}` to
    `{from}`. The capacity of a direction is raised to the MM maximum flow if it is smaller.
    """
    crossborder = mm[mm["sheet"] == "crossborder hydrogen"]
    flows = crossborder.pivot_table(index="node", columns="output", values="value")
    borders = flows.index.str.split("->")
    reverse = borders.str[1] + "->" + borders.str[0]
    mm_flow = pd.concat(
        [flows["Max [MWH2]"], -flows["Min [MWH2]"].set_axis(reverse)]
    ).clip(lower=0.0)
    nodes = n.buses.index[
        n.buses["carrier"].eq("H2") & n.buses.index.str.contains("h2")
    ]
    pipelines = n.links[
        n.links["carrier"].eq("H2 pipeline")
        & n.links["bus0"].isin(nodes)
        & n.links["bus1"].isin(nodes)
    ]
    corridors = pipelines["bus0"] + "->" + pipelines["bus1"]
    if corridors.duplicated().any():
        raise ValueError(
            f"Parallel H2 pipelines: {corridors[corridors.duplicated()].tolist()}"
        )
    df = compare(pipelines["p_nom"].set_axis(corridors), mm_flow.reindex(corridors))
    df = df[exceeds(df, tolerance) & df["difference"].gt(0)].rename_axis("corridor")
    df = df.assign(applied=True, reason="raise the capacity to the MM maximum flow")
    names = pd.Series(pipelines.index, index=corridors)[df.index]
    adjustments = set_adjustments(
        "Link", names.values, {"p_nom": df["mm"].values}, "h2_pipelines"
    )
    df = by_difference(df).reset_index()
    return Topic(df[["corridor", *COMPARISON, *DECISION]], adjustments)


def raise_must_run_penalty(n: pypsa.Network, penalty: float) -> Topic:
    """Raise the penalty of the soft PEMMDB must-run of all links that have one to `penalty`."""
    current = n.links["must_run_penalty"]
    current = current[current.gt(0)]
    df = compare(current, pd.Series(penalty, index=current.index))
    df = df.rename_axis("name").reset_index()
    df = df.assign(applied=True, reason="keep the PEMMDB must-run as in the MM")
    adjustments = set_adjustments(
        "Link", current.index, {"must_run_penalty": penalty}, "must_run"
    )
    return Topic(df, adjustments)


def align_price_bands(
    n: pypsa.Network, must_run_penalty: float
) -> tuple[Topic, pd.DataFrame]:
    """
    Dispatch the Other Non-RES price bands at their offer price including CO2, and bands with an offer price of 0 at their PEMMDB profile.

    Returns the topic and the must-run profiles (`p_min_pu_soft`) of the bands with an offer price of 0.
    """
    bands = n.links[n.links["carrier"].str.startswith(PRICE_BAND_CARRIER)]
    if not bands["bus2"].eq(CO2_BUS).all():
        raise ValueError(f"Other Non-RES price bands not emitting to {CO2_BUS}")
    names = bands.index.to_series()
    offer_price = names.str.extract(OFFER_PRICE_PATTERN, expand=False).astype(float)
    if offer_price.isna().any():
        raise ValueError(
            f"Other Non-RES price bands without offer price: {names[offer_price.isna()].tolist()}"
        )
    co2_price = -n.stores.at[CO2_BUS, "marginal_cost"]
    co2_cost = co2_price * bands["efficiency2"]
    marginal_cost = bands["marginal_cost"] - co2_cost
    df = pd.DataFrame(
        {
            "name": bands.index,
            "offer_price": offer_price,
            "co2_cost": co2_cost / bands["efficiency"],
            "sb": bands["marginal_cost"],
            "mm": marginal_cost,
            "difference": -co2_cost,
            "must_run": offer_price.eq(0),
            "applied": True,
            "reason": "subtract the CO2 cost, must-run at an offer price of 0",
        }
    )
    must_run = bands.index[offer_price.eq(0)]
    adjustments = [
        set_adjustments(
            "Link", bands.index, {"marginal_cost": marginal_cost.values}, "price_bands"
        ),
        set_adjustments(
            "Link", must_run, {"must_run_penalty": must_run_penalty}, "price_bands"
        ),
        set_adjustments(
            "Link", must_run, {"p_min_pu_soft": 1.0}, "price_bands", "profile"
        ),
    ]
    profiles = n.get_switchable_as_dense("Link", "p_max_pu", inds=must_run)
    return Topic(df, pd.concat(adjustments, ignore_index=True)), profiles


def backstop_price(mm: pd.DataFrame, sheet: str, technology: str) -> float:
    """Return the highest MM backstop price of `technology` of the nodes."""
    prices = mm_values(mm, sheet, BACKSTOP_PRICE, technology)
    if prices.empty:
        raise ValueError(f"No MM backstop price of {technology}")
    return prices.max()


def backstop_table(
    n: pypsa.Network, mm: pd.DataFrame, sheet: str, technology: str
) -> pd.DataFrame:
    """Return per node with an MM backstop of `technology` its capacity, the bus of `sheet` and the load shedding generator on it."""
    capacity = mm_values(mm, sheet, BACKSTOP_CAPACITY, technology)
    nodes = capacity.index
    buses = pd.Series(
        [node_bus(n, node, SHEET_BUS_CARRIERS[sheet]) for node in nodes], index=nodes
    )
    shedding = n.generators[n.generators["carrier"] == LOAD_SHEDDING_CARRIER]
    templates = pd.Series(shedding.index, index=shedding["bus"])
    df = pd.DataFrame({"sb": 0.0, "mm": capacity, "difference": capacity})
    df = df.assign(bus=buses, template=buses.map(templates))
    blocks = [
        (buses.isna(), f"no unique {SHEET_BUS_CARRIERS[sheet]} bus"),
        (df["template"].isna(), "no load shedding generator"),
    ]
    return decide(df, blocks, f"add the MM backstop of {technology}")


def add_ac_backstops(n: pypsa.Network, mm: pd.DataFrame) -> Topic:
    """Add a `DSR backup` generator with the MM backstop capacity and price on the AC bus of each node with an MM DSR backstop."""
    df = backstop_table(n, mm, "power", AC_BACKSTOP_TECHNOLOGY)
    df["price"] = backstop_price(mm, "power", AC_BACKSTOP_TECHNOLOGY)
    adjustments = [
        add_adjustments(
            "Generator",
            f"{node} {AC_BACKUP_CARRIER}",
            row.template,
            {
                "carrier": AC_BACKUP_CARRIER,
                "p_nom": row.mm,
                "marginal_cost": row.price,
            },
            "ac_backstop",
        )
        for node, row in df[df["applied"]].iterrows()
    ]
    return Topic(df.reset_index(), pd.concat(adjustments, ignore_index=True))


def smr_emission_factor(mm: pd.DataFrame) -> float:
    """Return the highest MM CO2 emissions per SMR generation of the H2 nodes (t/MWhH2)."""
    emissions = mm_values(mm, "hydrogen", "CO2 Emissions", "")
    generation = mm_values(mm, "hydrogen", "Annual generation", H2_BACKSTOP_TECHNOLOGY)
    generation = generation[generation.gt(0)] * GWH
    return emissions.reindex(generation.index).div(generation).max()


def add_h2_backstops(n: pypsa.Network, mm: pd.DataFrame) -> Topic:
    """Add an `H2 backup` link with the MM backstop capacity, price and emissions to the H2 bus of each node with an MM SMR backstop."""
    smr = n.links.index[n.links["carrier"].isin(SMR_CARRIERS)]
    if smr.empty or n.links.at[smr[0], "bus2"] != CO2_BUS:
        raise ValueError(f"No SMR link emitting to {CO2_BUS} to copy")
    price = backstop_price(mm, "hydrogen", H2_BACKSTOP_TECHNOLOGY)
    factor = smr_emission_factor(mm)
    fuel = price + factor * n.stores.at[CO2_BUS, "marginal_cost"]
    if fuel < 0:
        raise ValueError(f"MM backstop price {price} below its CO2 cost")
    df = backstop_table(n, mm, "hydrogen", H2_BACKSTOP_TECHNOLOGY)
    df = df.assign(price=price, emission_factor=factor, fuel_price=fuel)
    supply = {"carrier": H2_BACKUP_CARRIER}
    adjustments = [
        add_adjustments("Bus", H2_BACKUP_SUPPLY, GAS_BUS, supply, "h2_backstop"),
        add_adjustments(
            "Generator",
            H2_BACKUP_SUPPLY,
            GAS_BUS,
            supply | {"bus": H2_BACKUP_SUPPLY, "marginal_cost": fuel},
            "h2_backstop",
        ),
    ]
    adjustments += [
        add_adjustments(
            "Link",
            f"{node} {H2_BACKUP_CARRIER}",
            smr[0],
            {
                "bus0": H2_BACKUP_SUPPLY,
                "bus1": row.bus,
                "carrier": H2_BACKUP_CARRIER,
                "p_nom": row.mm,
                "efficiency": 1.0,
                "efficiency2": factor,
                "efficiency3": 0.0,
                "marginal_cost": 0.0,
            },
            "h2_backstop",
        )
        for node, row in df[df["applied"]].iterrows()
    ]
    return Topic(df.reset_index(), pd.concat(adjustments, ignore_index=True))


def add_external_exchanges(
    n: pypsa.Network, hourly: pd.DataFrame
) -> tuple[Topic, pd.DataFrame]:
    """Fix the power exchanges of SB nodes with MM nodes the SB lacks to the MM hourly flow, by an `external exchange` load per border."""
    flows = hourly[EXCHANGE_TECHNOLOGY]
    borders = flows.columns.to_series().str.split("->", expand=True)
    modelled = borders.isin(n.buses["location"].unique())
    borders = borders[modelled.sum(axis=1) == 1]
    exporter = modelled.loc[borders.index, 0]
    node = borders[0].where(exporter, borders[1])
    neighbour = borders[1].where(exporter, borders[0])
    withdrawal = flows[borders.index].mul(np.where(exporter, 1.0, -1.0))
    names = node + f" {EXCHANGE_CARRIER} " + neighbour
    buses = node.map(lambda location: node_bus(n, location, "AC"))
    if buses.isna().any():
        raise ValueError(f"No unique AC bus at {sorted(node[buses.isna()])}")
    template = n.loads_t.p_set.columns[0]
    energy = withdrawal.sum()
    df = pd.DataFrame(
        {
            "border": borders.index,
            "node": node,
            "neighbour": neighbour,
            "sb": 0.0,
            "mm": energy,
            "difference": energy,
            "applied": True,
            "reason": "fix to the MM hourly flow by a load (positive for exports)",
        }
    )
    adjustments = [
        add_adjustments(
            "Load",
            names[border],
            template,
            {"bus": buses[border], "carrier": EXCHANGE_CARRIER},
            "external_exchanges",
        )
        for border in borders.index
    ]
    adjustments.append(
        set_adjustments("Load", names, {"p_set": 1.0}, "external_exchanges", "profile")
    )
    profiles = pd.DataFrame(
        {
            names[border]: mm_profile(withdrawal[border], 1.0, n.snapshots).iloc[:, 0]
            for border in borders.index
        },
        index=n.snapshots,
    )
    return Topic(df, pd.concat(adjustments, ignore_index=True)), profiles


def build_corrections(
    n: pypsa.Network,
    mm: pd.DataFrame,
    hourly: pd.DataFrame,
    technology_map: pd.DataFrame,
    tolerance: float,
    must_run_penalty: float,
) -> tuple[dict[str, pd.DataFrame], pd.DataFrame]:
    """
    Compare the SB network with the MM results and derive the corrections.

    Parameters
    ----------
    n : pypsa.Network
        Simplified SB network with its dispatch.
    mm : pd.DataFrame
        MM results, see `clean_tyndp_cba_market_outputs`.
    hourly : pd.DataFrame
        MM hourly generation per technology and node, see `clean_tyndp_cba_market_outputs`.
    technology_map : pd.DataFrame
        TYNDP technology map with the MM technology (`cba_market_model_technology`) and the
        role in the MM native demand (`cba_market_model_demand`) per SB carrier.
    tolerance : float
        Relative deviation above which a difference is reported and corrected.
    must_run_penalty : float
        Penalty in EUR per MWh_e below the PEMMDB must-run.

    Returns
    -------
    tuple[dict[str, pd.DataFrame], pd.DataFrame]
        One table per topic and the applied `adjustments`, and the time series of the `profile`
        adjustments.
    """
    is_node = mm["sheet"].str.startswith("crossborder") | mm["node"].isin(
        n.buses.location
    )
    mm = mm[is_node]
    technologies = market_model_map(technology_map, "cba_market_model_technology")
    roles = market_model_map(technology_map, "cba_market_model_demand")
    components = map_components(n, technologies, technology_sheets(mm, technologies))
    capacities = compare_capacities(components, mm, technologies, tolerance)
    capacity_factors, profiles = compare_capacity_factors(
        n, components, mm, hourly, tolerance
    )
    exchanges, exchange_profiles = add_external_exchanges(n, hourly)
    demand, demand_profiles = compare_demand(n, mm, hourly, roles, tolerance)
    price_bands, must_run_profiles = align_price_bands(n, must_run_penalty)
    topics = {
        "capacities": add_missing_capacities(
            n, components, technologies, capacities, mm
        ),
        "demand": demand,
        "capacity_factors": capacity_factors,
        "inflows": compare_inflows(n, mm, components, tolerance),
        "import_corridors": compare_import_corridors(n, mm, tolerance),
        "h2_pipelines": compare_h2_pipelines(n, mm, tolerance),
        "must_run": raise_must_run_penalty(n, must_run_penalty),
        "price_bands": price_bands,
        "ac_backstop": add_ac_backstops(n, mm),
        "h2_backstop": add_h2_backstops(n, mm),
        "external_exchanges": exchanges,
    }
    adjustments = [topic.adjustments for topic in topics.values()]
    sheets = {name: topic.table for name, topic in topics.items()}
    sheets |= {"adjustments": pd.concat(adjustments, ignore_index=True)}
    profiles = [profiles, demand_profiles, exchange_profiles, must_run_profiles]
    return sheets, pd.concat(profiles, axis=1)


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
    technology_map = pd.read_csv(snakemake.input.technology_map)

    if mm.empty:
        sheets = {"adjustments": pd.DataFrame(columns=ADJUSTMENT_COLUMNS)}
        profiles = pd.DataFrame(index=n.snapshots)
    else:
        hourly = pd.read_csv(
            snakemake.input.market_profiles, header=[0, 1], index_col=0
        )
        sheets, profiles = build_corrections(
            n,
            mm,
            hourly,
            technology_map,
            snakemake.params.tolerance,
            snakemake.params.must_run_penalty,
        )
    for topic, df in sheets.items():
        applied = df["applied"].sum() if "applied" in df else len(df)
        logger.info(f"{topic}: {len(df)} rows, {applied} applied")

    with pd.ExcelWriter(snakemake.output.corrections) as writer:
        for topic, df in sheets.items():
            df.to_excel(writer, sheet_name=topic, index=False)
    profiles.to_csv(snakemake.output.profiles)
