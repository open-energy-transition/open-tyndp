# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT
"""
Simplify scenario building network for CBA analysis.

Creates the base CBA network with:
- Fixed optimal capacities from scenario building
- Hurdle costs on DC links
- Extended primary fuel source capacities
- Unlimited CO2 sequestration store capacities
- Convert bidirectional DC links to unidirectional links
- Fix the flexible demand of EVs and hybrid heat pumps, which the TYNDP CBA market model books
  as native demand: the subsystems on the bus carriers `FLEXIBLE_DEMAND_BUS_CARRIERS` are
  removed and their links to the rest of the network are replaced by loads of the scenario
  building dispatch, one per bus and link carrier (e.g. `DE00 BEV charger`)
- Merge the behind-the-meter generation into the prosumer load of its bus, like the native
  demand of the market model

**Inputs**

- Solved network from scenario building workflow

**Outputs**

- `resources/cba/networks/simple_{horizon}.nc`: Simplified network for CBA
"""

import logging

import pandas as pd
import pypsa
from numpy import inf

from scripts._helpers import configure_logging, set_scenario_config

logger = logging.getLogger(__name__)

FLEXIBLE_DEMAND_BUS_CARRIERS = [
    "EV Street Fixed",
    "EV Prosumer Fixed",
    "EV Street Commuter",
    "EV Prosumer Commuter",
    "EV Street Non-Commuter",
    "EV Prosumer Non-Commuter",
    "CH4 hybrid heat",
    "H2 hybrid heat",
]
BEHIND_THE_METER_LOAD_CARRIERS = ["electricity prosumer btm"]
PROSUMER_LOAD_CARRIER = "electricity prosumer"


def extend_primary_fuel_sources(
    n: pypsa.Network, tyndp_conventional_carriers: list
) -> None:
    """
    Set infinite capacity for primary fuel source generators.

    Rolling horizon with fixed capacities can artificially limit peak fuel production.
    Primary fuel sources have no capital costs, so unlimited capacity ensures
    sufficient supply without affecting the objective function.

    Both p_nom and p_nom_opt are set so that the capacity is not overwritten by
    `n.optimize.fix_optimal_capacities()`, which resets p_nom from p_nom_opt.

    Parameters
    ----------
    n : pypsa.Network
        Network to modify.
    tyndp_conventional_carriers : list
        List of conventional carrier names from TYNDP data, which may include
        fuel sub-types (e.g., 'oil-light', 'oil-heavy'). These are grouped by
        their base fuel type (e.g., 'oil').

    Returns
    -------
    None
        Network is modified in place.
    """
    # split for 'oil-light', 'oil-heavy', 'oil-shale' -> 'oil'
    primary_fuel_carriers = pd.Series(
        [carrier.split("-")[0] for carrier in tyndp_conventional_carriers]
    ).unique()
    mask = n.generators.carrier.str.contains("|".join(primary_fuel_carriers))
    gen_i = n.generators[mask].index
    n.generators.loc[gen_i, ["p_nom", "p_nom_opt"]] = inf


def extend_co2_sequestration_stores(n: pypsa.Network) -> None:
    """
    Set infinite capacity for the "co2 sequestered" stores.

    Their optimal capacity equals the volume sequestered in scenario building.
    Fixing it would cap sequestration below the `co2_sequestration_limit` global
    constraint, which is the actual limit. Both e_nom and e_nom_opt are set so
    that `n.optimize.fix_optimal_capacities()` does not overwrite the capacity.

    Parameters
    ----------
    n : pypsa.Network
        Network to modify in place.
    """
    store_i = n.stores.index[n.stores.carrier == "co2 sequestered"]
    n.stores.loc[store_i, ["e_nom", "e_nom_opt"]] = inf


def fix_flexible_demand(n: pypsa.Network, bus_carriers: list[str]) -> None:
    """
    Replace the subsystems on `bus_carriers` by loads of their dispatch.

    Each link between a subsystem bus and another bus is replaced by its dispatched flow at
    the other bus, summed per bus and link carrier into a load named `{bus} {carrier}`. The
    subsystem buses and all components attached to them are removed.

    Parameters
    ----------
    n : pypsa.Network
        Solved network to modify in place.
    bus_carriers : list[str]
        Bus carriers of the subsystems to fix (e.g. `EV Street Fixed`).
    """
    inside = n.buses.index[n.buses["carrier"].isin(bus_carriers)]
    ports = n.components.links.ports
    touches = pd.concat([n.links[f"bus{p}"].isin(inside) for p in ports], axis=1)
    flows = []
    for port in ports:
        bus = n.links[f"bus{port}"]
        at = bus.index[touches.any(axis=1) & ~bus.isin([*inside, ""])]
        keys = pd.MultiIndex.from_arrays([bus[at], n.links.loc[at, "carrier"]])
        p = n.links_t[f"p{port}"].reindex(columns=at, fill_value=0.0)
        flows.append(p.T.set_axis(keys).groupby(level=[0, 1]).sum().T)
    flows = pd.concat(flows, axis=1).T.groupby(level=[0, 1]).sum().T
    names = flows.columns.map(" ".join)
    n.add(
        "Load",
        names,
        bus=flows.columns.get_level_values(0),
        carrier=flows.columns.get_level_values(1),
        p_set=flows.set_axis(names, axis=1),
    )
    for c in n.components[sorted(n.branch_components | n.one_port_components)]:
        ports = [c.static[f"bus{port}"].isin(inside) for port in c.ports]
        n.remove(c.name, c.static.index[pd.concat(ports, axis=1).any(axis=1)])
    n.remove("Bus", inside)
    logger.info(
        f"Fixed the flexible demand of {len(inside)} buses by {len(names)} loads: "
        f"{(flows.sum() / 1e6).groupby(level=1).sum().round(1).to_dict()} TWh"
    )


def merge_loads(n: pypsa.Network, carriers: list[str], into: str) -> None:
    """Add the `p_set` of the loads of `carriers` to the load of carrier `into` on the same bus and remove them."""
    merged = n.loads.index[n.loads["carrier"].isin(carriers)]
    targets = n.loads[n.loads["carrier"] == into]
    target = pd.Series(targets.index, index=targets["bus"])
    names = n.loads.loc[merged, "bus"].map(target)
    if names.isna().any():
        raise ValueError(f"No {into} load on the bus of {sorted(merged[names.isna()])}")
    p_set = n.get_switchable_as_dense("Load", "p_set", inds=merged)
    added = p_set.T.groupby(names).sum().T
    n.loads_t.p_set[added.columns] = (
        n.get_switchable_as_dense("Load", "p_set", inds=added.columns) + added
    )
    n.remove("Load", merged)
    logger.info(f"Merged {len(merged)} loads of {carriers} into {into} loads")


def make_links_unidirectional(n: pypsa.Network, carrier: tuple = ("DC",)) -> None:
    """
    Split bidirectional DC links into two unidirectional links.
    Links with p_min_pu < 0 are capped at p_min_pu=0, and a new reversed-flow
    link is added carrying the negative capacity as a positive p_nom in the
    opposite direction. The reversed link has zero capital cost and length,
    since it represents existing capacity already accounted for by the
    original link.

    Parameters
    ----------
    n : pypsa.Network
        Network to modify.
    carrier : tuple
        Carrier names identifying DC links to check for bidirectional flow.

    Returns
    -------
    None
        Network is modified in place.
    """
    # Get bi-directional links
    dc_links = n.links[n.links.carrier.isin(carrier)]
    bidirectional_i = dc_links[dc_links.p_min_pu < 0].index

    # Define reverse links
    rev_links = (
        n.links.loc[bidirectional_i]
        .copy()
        .rename({"bus0": "bus1", "bus1": "bus0"}, axis=1)
    )

    # Set capacity
    p_nom = (rev_links.p_min_pu * rev_links.p_nom).abs()
    rev_links["p_nom"] = p_nom
    rev_links["p_nom_min"] = p_nom
    rev_links["p_nom_opt"] = p_nom

    # Set links to uni-directional
    n.links.loc[bidirectional_i, "p_min_pu"] = 0
    rev_links["p_min_pu"] = 0

    # Avoid double counting of capital costs
    rev_links["length_original"] = rev_links["length"]
    rev_links["capital_cost"] = 0
    rev_links["length"] = 0
    rev_links["reversed"] = True

    # Rename index to follow convention bus0-bus1-suffix
    rev_links.index = rev_links.index.map(
        lambda x: "-".join([x.split("-")[1], x.split("-")[0], *x.split("-")[2:]])
    )

    n.links = pd.concat([n.links, rev_links])


if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake(
            "simplify_sb_network",
            horizon="2030",
            run="NT",
            configfiles=["config/config.tyndp.yaml"],
        )

    configure_logging(snakemake)
    set_scenario_config(snakemake)

    # Load the solved network from scenario building
    n = pypsa.Network(snakemake.input.network)

    # Make DC links uni-directional
    make_links_unidirectional(n)

    # Extend primary fuel sources capacity
    tyndp_conventional_carriers = snakemake.params.tyndp_conventional_carriers
    extend_primary_fuel_sources(n, tyndp_conventional_carriers)

    # Extend CO2 sequestration store capacity
    extend_co2_sequestration_stores(n)

    # TODO: in the case of a perfect foresight network we need to extract a single planning horizon here

    # Fix optimal capacities from scenario building
    n.optimize.fix_optimal_capacities()

    # Add hurdle costs to DC links
    # Hurdle costs: 0.01 €/MWh (p.20, 104 TYNDP 2024 CBA implementation guidelines)
    hurdle_costs = snakemake.params.hurdle_costs

    n.links.loc[n.links.carrier == "DC", "marginal_cost"] = hurdle_costs
    logger.info(f"Applied hurdle costs of {hurdle_costs} EUR/MWh to DC links")

    fix_flexible_demand(n, FLEXIBLE_DEMAND_BUS_CARRIERS)
    merge_loads(n, BEHIND_THE_METER_LOAD_CARRIERS, PROSUMER_LOAD_CARRIER)

    # Save base network
    n.export_to_netcdf(snakemake.output.network)
    logger.info(f"Saved CBA base network to {snakemake.output.network}")
