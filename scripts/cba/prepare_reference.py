# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT

"""
Prepare the CBA reference network of a planning horizon.

Applies the adjustments from `fix_reference_sb_to_cba` to the simplified SB network: the reference
grid adjustments (CBA reference grid total minus SB reference grid total, per link and direction)
and, where available, the market model corrections (installed capacities, electricity demand,
capacity factors, hydro inflows, H2 import corridors and pipelines, must-run penalty and Other Non-RES price bands). Each adjustment changes one attribute of
one component. An `add` or `scale` adjusts the current value, a `set` replaces it and a `profile`
replaces the time series by the component's column of the market model profiles. An
`add_component` adds the component as a copy of the component named by its value, before the
other adjustments set its buses and capacity. An adjusted `marginal_cost` also replaces
`marginal_cost_original`, the cost without noise that the indicators use. The SB network itself is not changed. Time-varying attributes are
adjusted in every snapshot where the component has a time series, otherwise its static value.
`p_max_pu` is clipped at 1. Planning horizons other than 2030 and 2040 use the grid adjustments of
2040.

**Inputs**

- `rules.simplify_sb_network.output.network`: Simplified SB network
- `resources/cba/reference_sb_to_cba_{horizon}.csv`: Adjustments per component and attribute
- `resources/cba/sb_to_cba_profiles_{horizon}.csv` (optional): Time series of the `profile`
  adjustments

**Outputs**

- `resources/cba/networks/reference_{horizon}.nc`: CBA reference network
"""

import logging
import operator

import pandas as pd
import pypsa

from scripts._helpers import (
    configure_logging,
    sanitize_custom_columns,
    set_scenario_config,
)

logger = logging.getLogger(__name__)

OPERATIONS = {
    "add": operator.add,
    "scale": operator.mul,
    "set": lambda current, value: value,
}
UPPER_BOUNDS = {"p_max_pu": 1.0}
STRING_ATTRIBUTES = [
    "template",
    "bus",
    "bus0",
    "bus1",
    "carrier",
    "location",
    "country",
]
PORTS = ["bus", "bus0", "bus1"]


def drop_links_with_unknown_bus(
    n: pypsa.Network, adjustments: pd.DataFrame
) -> pd.DataFrame:
    """Return the adjustments without the grid links `{bus0}-{bus1}-DC` that have a bus outside the network."""
    links = adjustments[
        (adjustments["component"] == "Link")
        & (adjustments["topic"] == "reference grid")
    ]
    missing = links.loc[~links["name"].isin(n.links.index), "name"]
    unknown_bus = missing[
        [
            not set(name.removesuffix("-DC").split("-")) <= set(n.buses.index)
            for name in missing
        ]
    ]
    if not unknown_bus.empty:
        logger.warning(
            f"Skipping reference grid adjustments for links with a bus not in the network: {', '.join(unknown_bus)}"
        )
    return adjustments.drop(unknown_bus.index)


def add_components(n: pypsa.Network, adjustments: pd.DataFrame) -> None:
    """Add each component of the `add_component` adjustments as a copy of its template, in place."""
    for row in adjustments.itertuples():
        component = n.components[row.component]
        if row.name in component.static.index:
            raise ValueError(
                f"Cannot add {row.component} {row.name}: it already exists"
            )
        inputs = component.defaults.index[component.defaults["status"] != "Output"]
        inputs = inputs.intersection(component.static.columns)
        static = component.static.loc[row.value]
        n.add(row.component, row.name, **static[inputs].dropna().to_dict())
        custom = static.index.difference(component.defaults.index)
        component.static.loc[row.name, custom] = static[custom]
        for attribute, dynamic in component.dynamic.items():
            if attribute in inputs and row.value in dynamic.columns:
                dynamic[row.name] = dynamic[row.value]
    sanitize_custom_columns(n)


def apply_reference_adjustments(
    n: pypsa.Network, adjustments_fn: str, profiles: pd.DataFrame
) -> None:
    """
    Apply the adjustments to the network, in place.

    Components of `add_component` adjustments are added first, as copies of the component named
    by `value`. The other adjustments are then applied in order.

    Parameters
    ----------
    n : pypsa.Network
        Simplified SB network.
    adjustments_fn : str
        Path to the adjustments with the columns `component`, `name`, `attribute`,
        `operation` (`add`, `scale`, `set`, `profile` or `add_component`), `value` and `topic`.
    profiles : pd.DataFrame
        Time series per component name of the `profile` adjustments, on the network snapshots.

    Raises
    ------
    ValueError
        If an adjustment has an unknown operation, refers to a component missing from the
        network, adds an existing component, leaves a changed component with a bus missing
        from the network, or leads to a negative `p_nom`.
    """
    adjustments = drop_links_with_unknown_bus(
        n, pd.read_csv(adjustments_fn, dtype={"value": str})
    )

    unknown = set(adjustments["operation"]) - {*OPERATIONS, "profile", "add_component"}
    if unknown:
        raise ValueError(f"Unknown adjustment operations: {sorted(unknown)}")
    added = adjustments["operation"] == "add_component"
    add_components(n, adjustments[added])
    adjustments = adjustments[~added]

    absent = [
        f"{row.component} {row.name}"
        for row in adjustments.itertuples()
        if row.name not in n.components[row.component].static.index
    ]
    if absent:
        raise ValueError(
            f"Reference adjustments for components missing from the network: {', '.join(absent)}"
        )

    for row in adjustments.itertuples():
        component = n.components[row.component]
        if row.operation == "profile":
            component.dynamic[row.attribute][row.name] = profiles[row.name].clip(
                upper=UPPER_BOUNDS.get(row.attribute)
            )
            continue
        apply = OPERATIONS[row.operation]
        if row.attribute in STRING_ATTRIBUTES:
            value = row.value
        else:
            value = float(row.value)
        upper = UPPER_BOUNDS.get(row.attribute)
        dynamic = component.dynamic.get(row.attribute)
        if dynamic is not None and row.name in dynamic.columns:
            dynamic[row.name] = apply(dynamic[row.name], value)
            dynamic[row.name] = dynamic[row.name].clip(upper=upper)
        else:
            value = apply(component.static.at[row.name, row.attribute], value)
            component.static.at[row.name, row.attribute] = (
                value if upper is None else min(value, upper)
            )

    costs = adjustments[adjustments["attribute"] == "marginal_cost"]
    for component, names in costs.groupby("component")["name"].unique().items():
        static = n.components[component].static
        if "marginal_cost_original" in static:
            static.loc[names, "marginal_cost_original"] = static["marginal_cost"]

    changed = adjustments.drop_duplicates(["component", "name"])
    unknown_bus = [
        f"{row.component} {row.name}"
        for row in changed.itertuples()
        for port in PORTS
        if port in n.components[row.component].static
        and n.components[row.component].static.at[row.name, port] not in n.buses.index
    ]
    if unknown_bus:
        raise ValueError(
            f"Reference adjustments leave components with a bus missing from the network: {', '.join(unknown_bus)}"
        )

    p_nom = adjustments[adjustments["attribute"] == "p_nom"]
    negative = [
        f"{row.component} {row.name}"
        for row in p_nom.itertuples()
        if n.components[row.component].static.at[row.name, "p_nom"] < 0
    ]
    if negative:
        raise ValueError(
            f"Reference adjustments lead to negative p_nom for: {', '.join(negative)}"
        )

    for topic, group in adjustments.groupby("topic"):
        logger.info(f"Applied {len(group)} {topic} adjustments")


if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake(
            "prepare_reference",
            horizon="2030",
            run="NT",
            configfiles=["config/config.tyndp.yaml"],
        )

    configure_logging(snakemake)
    set_scenario_config(snakemake)

    n = pypsa.Network(snakemake.input.network)

    profiles = pd.DataFrame(index=n.snapshots)
    if snakemake.input.profiles:
        profiles = pd.read_csv(snakemake.input.profiles, index_col=0, parse_dates=True)
        if not profiles.index.equals(n.snapshots):
            raise ValueError("Market model profiles do not match the network snapshots")
    apply_reference_adjustments(n, snakemake.input.adjustments, profiles)

    n.export_to_netcdf(snakemake.output.network)
