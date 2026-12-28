# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT

"""
Compare the simplified SB network with the TYNDP 2026 CBA market model (MM) and derive the
corrections that align the CBA reference network with the MM.

The SB inputs of a weather-scenario run correspond to the MM run of the same weather
scenario. Each topic is written to its own sheet, rows within tolerance are omitted. Rows hold
the SB and the MM value, their difference (MM - SB), whether the correction is applied
(`applied`) and why (`reason`).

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
- `adjustments`: Applied corrections per component (`component`, `name`, `attribute`,
  `operation` (`scale`, `set`, `profile` or `add_component`), `value`, `topic`), read by
  `fix_reference_sb_to_cba`. A `profile` sets the `attribute` time series to the component's
  column of the profiles output.

**Inputs**

- `resources/cba/networks/simple_{horizon}.nc`: Simplified SB network with its dispatch
- `resources/cba/market_outputs_{horizon}.csv`: MM yearly results of the run's weather
  scenario. If empty (no MM run, e.g. 2030), no topic is written
- `data/tyndp_technology_map.csv`: MM technology (`cba_market_model_technology`) per SB carrier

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

logger = logging.getLogger(__name__)

COMPARISON = ["sb", "mm", "difference"]
DECISION = ["applied", "reason"]
BIOFUEL_SUFFIX = " biofuel"
DEDICATED_RES = "-dres"
NO_SB_CAPACITY = "no SB capacity to scale"
ADJUSTMENT_COLUMNS = ["component", "name", "attribute", "operation", "value", "topic"]
SHEET_BUS_CARRIERS = {"power": "AC", "hydrogen": "H2"}
PORTS = ["bus", "bus0", "bus1"]

Mask = pd.Series | np.ndarray | list[bool]


@dataclass
class Topic:
    """Comparison table of a topic, its adjustments and the time series of its `profile` adjustments."""

    table: pd.DataFrame
    adjustments: pd.DataFrame
    profiles: pd.DataFrame | None = None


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
    df: pd.DataFrame, blocks: list[tuple[Mask, str]], default: str
) -> pd.DataFrame:
    """Return `df` with `applied` unless a mask of `blocks` holds, and the `reason` of the first matching mask, else `default`."""
    masks = [np.asarray(mask, dtype=bool) for mask, _ in blocks]
    reasons = np.select(masks, [reason for _, reason in blocks], default)
    return df.assign(applied=~np.logical_or.reduce(masks), reason=reasons)


def scale_adjustments(
    components: pd.DataFrame, factors: pd.Series, attribute: str, topic: str
) -> pd.DataFrame:
    """Return `scale` adjustments of `attribute` for the components of each group in the index of `factors`."""
    df = components.merge(factors.rename("value").reset_index(), on=factors.index.names)
    df = df.assign(attribute=attribute, operation="scale", topic=topic)
    return df[ADJUSTMENT_COLUMNS]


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
    attributes = set_adjustments(component, [name], values, topic)
    return pd.concat([added, attributes], ignore_index=True)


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
    duplicated = values.index[values.index.duplicated()]
    if not duplicated.empty:
        raise ValueError(
            f"Carriers with several values of {column}: {list(duplicated)}"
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
            fed = df["bus0"].map(n.buses.carrier)
            df["technology"] = fed.map(technologies).fillna(df["technology"])
            df["sheet"] = df["technology"].map(sheets)
            at_bus0 = fed == df["sheet"].map(SHEET_BUS_CARRIERS)
            output = ~at_bus0 & (df["bus0"].map(n.buses.unit) != "MWh_el")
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


def biofuel_families(mm: pd.DataFrame) -> dict[str, list[str]]:
    """Return per node the lower-case fuel prefixes (e.g. `hard coal`) that the MM converts to biofuel capacity."""
    capacity = mm_values(mm, "power", "Installed Capacities")
    capacity = capacity[capacity > 0].reset_index()
    biofuel = capacity[capacity["technology"].str.endswith(BIOFUEL_SUFFIX)]
    families = biofuel["technology"].str.removesuffix(BIOFUEL_SUFFIX).str.lower()
    return families.groupby(biofuel["node"]).agg(list).to_dict()


def stranded_dedicated_res(
    n: pypsa.Network, node: str, carriers: pd.Index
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
    name = f"{node} {n.buses.at[bus, 'carrier']}"
    grid = n.buses.loc[node_bus(n, node, "AC")]
    values = {"location": node, **grid[["country", "x", "y"]].to_dict()}
    frames = [add_adjustments("Bus", name, bus, values, "capacities")]
    for store, e_nom in n.stores.loc[n.stores["bus"] == bus, "e_nom"].items():
        store_name = f"{node} {n.stores.at[store, 'carrier']} market model"
        values = {"bus": name, "e_nom": e_nom * ratio}
        frames.append(add_adjustments("Store", store_name, store, values, "capacities"))
    return name, pd.concat(frames, ignore_index=True)


def clone_buses(
    n: pypsa.Network,
    template: pd.Series,
    node: str,
    mm: pd.DataFrame,
    ratio: float,
    added: dict[tuple[str, str], str],
) -> tuple[dict[str, str] | None, list[pd.DataFrame]]:
    """
    Return the buses of a copy of `template` at `node`, and the adjustments that add missing storage buses.

    The bus at the mapped port and buses at the location of the template node are taken at
    `node` with the same carrier. A non-port bus of a carrier that `node` lacks is added once
    with `clone_storage_bus` and recorded in `added`. Other buses are the unique bus of the
    same carrier located at an MM node of the country of `node`. The buses are None if a bus
    is not unique.
    """
    component = n.components[template["component"]].static
    country = node_country(pd.Index([node]))[0]
    in_country = n.buses["location"].isin(mm["node"]) & (
        node_country(n.buses["location"]) == country
    )
    buses = {}
    frames = []
    for port in [p for p in PORTS if p in component]:
        bus = component.at[template["name"], port]
        carrier = n.buses.at[bus, "carrier"]
        local = n.buses.at[bus, "location"] == template["node"]
        mapped = port == template["port"]
        at_node = (n.buses["location"] == node) & (n.buses["carrier"] == carrier)
        if local and not mapped and not at_node.any():
            if (node, carrier) not in added:
                added[node, carrier], adjustments = clone_storage_bus(
                    n, bus, node, ratio
                )
                frames.append(adjustments)
            buses[port] = added[node, carrier]
        elif local or mapped:
            buses[port] = node_bus(n, node, carrier)
        else:
            candidates = n.buses.index[in_country & (n.buses["carrier"] == carrier)]
            buses[port] = candidates[0] if len(candidates) == 1 else None
    if None in buses.values():
        return None, []
    return buses, frames


def add_missing_capacity(
    n: pypsa.Network,
    row: pd.Series,
    carriers: pd.Index,
    candidates: pd.DataFrame,
    mm: pd.DataFrame,
    added: dict[tuple[str, str], str],
) -> tuple[bool, str, list[pd.DataFrame]]:
    """
    Return whether and why the MM capacity of a technology that the SB lacks at a node is added, and the adjustments.

    Stranded dedicated RES generators of the technology at the node (on a bus without links)
    are moved to the node's grid bus and scaled to the MM capacity. Otherwise a copy of the
    nearest of `candidates` is added with the MM capacity, see `clone_buses`.
    """
    node = row["node"]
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
        return True, reason, adjustments
    if candidates.empty:
        return False, "no SB component of the technology to copy", []
    template = nearest(n, candidates, node)
    ratio = row["mm"] / template["capacity"]
    buses, storage = clone_buses(n, template, node, mm, ratio, added)
    if buses is None:
        return False, "no unique bus for a copy of the technology", []
    name = f"{node} {template['carrier']} market model"
    values = {**buses, "p_nom": ratio * template["p_nom"]}
    copy = add_adjustments(
        template["component"], name, template["name"], values, "capacities"
    )
    return True, f"add a copy of {template['name']}", [*storage, copy]


def compare_capacities(
    n: pypsa.Network,
    components: pd.DataFrame,
    mm: pd.DataFrame,
    technologies: pd.Series,
    tolerance: float,
) -> Topic:
    """
    Compare the installed capacities per sheet, node and technology, with `p_nom` adjustments.

    Capacities without SB capacity to scale are added if the MM capacity is active (annual
    generation or consumption), see `add_missing_capacity`.
    """
    sb = components.groupby(["sheet", "node", "technology"])["capacity"].sum()
    mm_capacity = pd.concat(
        {s: mm_values(mm, s, "Installed Capacities") for s in SHEET_BUS_CARRIERS},
        names=["sheet"],
    )
    mapped = mm_capacity.index.get_level_values("technology").isin(technologies)
    table = compare(sb, mm_capacity[mapped])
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
    df = by_difference(decide(df, blocks, "scale p_nom by MM / SB"))
    df["unit"] = np.where(df["sheet"] == "hydrogen", "MWH2", "MW")

    candidates = components[components["p_nom"].gt(0)]
    applied = df[df["applied"]].set_index(["sheet", "node", "technology"])
    frames = [
        scale_adjustments(
            candidates, applied["mm"] / applied["sb"], "p_nom", "capacities"
        )
    ]

    activity = pd.concat(
        {s: mm_values(mm, s, "Annual generation").abs() for s in SHEET_BUS_CARRIERS},
        names=["sheet"],
    )
    added = {}
    for i, row in df[df["reason"].eq(NO_SB_CAPACITY)].iterrows():
        key = (row["sheet"], row["node"], row["technology"])
        if activity.get(key, 0.0) <= 0:
            df.loc[i, DECISION] = [False, "MM capacity is idle"]
            continue
        carriers = technologies.index[technologies == row["technology"]]
        matches = candidates[
            candidates["sheet"].eq(row["sheet"])
            & candidates["technology"].eq(row["technology"])
        ]
        added_capacity, reason, adjustments = add_missing_capacity(
            n, row, carriers, matches, mm, added
        )
        df.loc[i, DECISION] = [added_capacity, reason]
        frames.extend(adjustments)

    columns = ["sheet", "node", "technology", "unit", *COMPARISON, *DECISION]
    return Topic(df[columns], pd.concat(frames, ignore_index=True))


def compare_market_model(
    n: pypsa.Network,
    mm: pd.DataFrame,
    technology_map: pd.DataFrame,
    tolerance: float,
) -> dict[str, Topic]:
    """
    Compare the SB network with the MM results per topic and derive the corrections.

    Parameters
    ----------
    n : pypsa.Network
        Simplified SB network with its dispatch.
    mm : pd.DataFrame
        MM results, see `clean_tyndp_cba_market_outputs`.
    technology_map : pd.DataFrame
        TYNDP technology map with the MM technology (`cba_market_model_technology`) per SB
        carrier.
    tolerance : float
        Relative deviation above which a difference is reported and corrected.
    """
    mm = mm[mm["node"].isin(n.buses.location)]
    technologies = market_model_map(technology_map, "cba_market_model_technology")
    components = map_components(n, technologies, technology_sheets(mm, technologies))
    return {
        "capacities": compare_capacities(n, components, mm, technologies, tolerance),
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
    technology_map = pd.read_csv(snakemake.input.technology_map)

    topics = {}
    if not mm.empty:
        topics = compare_market_model(n, mm, technology_map, snakemake.params.tolerance)

    sheets = {name: topic.table for name, topic in topics.items()}
    adjustments = [topic.adjustments for topic in topics.values()]
    sheets["adjustments"] = pd.concat(
        adjustments or [pd.DataFrame(columns=ADJUSTMENT_COLUMNS)], ignore_index=True
    )
    for topic, df in sheets.items():
        applied = df["applied"].sum() if "applied" in df else len(df)
        logger.info(f"{topic}: {len(df)} rows, {applied} applied")

    with pd.ExcelWriter(snakemake.output.corrections) as writer:
        for topic, df in sheets.items():
            df.to_excel(writer, sheet_name=topic, index=False)
    profiles = [t.profiles for t in topics.values() if t.profiles is not None]
    pd.concat([pd.DataFrame(index=n.snapshots), *profiles], axis=1).to_csv(
        snakemake.output.profiles
    )
