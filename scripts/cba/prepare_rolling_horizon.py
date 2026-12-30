# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT

"""
Prepare network for cost-benefit analysis rolling horizon dispatch.

Modifications applied:
- cyclic_carriers: keep cyclicity (short-term, e.g., batteries)
- All other stores/storage units: disable cyclicity, apply marginal storage
  value, and set initial state of charge from perfect foresight for those
  that were cyclic in the full-year optimisation
- soc_boundary_carriers: pin store levels at rolling horizon
  window boundaries to the perfect foresight solution
- Keep, drop, budget or price global constraints as configured in `cba.global_constraints`
- Disable volume limits (e_sum_min/e_sum_max)
"""

import logging
from fnmatch import fnmatchcase

import pandas as pd
import pypsa
import xarray as xr
from numpy import inf, isfinite, outer

from scripts._helpers import configure_logging, set_scenario_config
from scripts.solve_network import GLOBAL_CONSTRAINT_LHS, LINK_FLOW_COEFFICIENTS

logger = logging.getLogger(__name__)


def disable_store_cyclicity(
    n: pypsa.Network,
    cyclic_carriers: list[str] | None = None,
):
    """
    Enforce cyclic state-of-charge only for cyclic_carriers within each
    rolling horizon window. All other stores and storage units are made
    non-cyclic for long-term seasonal storage.

    Parameters
    ----------
    n : pypsa.Network
        Network to modify in place.
    cyclic_carriers : list[str] or None, optional
        Carriers that remain cyclic. Default is None (treated as empty list).
    """
    if cyclic_carriers is None:
        cyclic_carriers = []

    # Disable cyclicity for stores (except cyclic_carriers)
    has_e_cyclic = n.stores["e_cyclic"]
    is_cyclic_carrier = n.stores["carrier"].isin(cyclic_carriers)
    to_disable = has_e_cyclic & ~is_cyclic_carrier

    if to_disable.any():
        n.stores.loc[to_disable, "e_cyclic"] = False

    # Disable cyclicity for storage units (except cyclic_carriers)
    has_cyclic_soc = n.storage_units["cyclic_state_of_charge"]
    is_cyclic_carrier_su = n.storage_units["carrier"].isin(cyclic_carriers)
    to_disable_su = has_cyclic_soc & ~is_cyclic_carrier_su

    if to_disable_su.any():
        n.storage_units.loc[to_disable_su, "cyclic_state_of_charge"] = False


def resample_msv_to_target(
    msv: pd.DataFrame,
    target_snapshots: pd.DatetimeIndex,
    method: str = "ffill",
    msv_weightings: pd.Series | None = None,
    target_weightings: pd.Series | None = None,
    initial: pd.Series | None = None,
) -> pd.DataFrame:
    """
    Resample marginal storage value from extraction resolution to target resolution.

    Parameters
    ----------
    msv : pd.DataFrame
        MSV data from extraction (e.g., 24h resolution).
    target_snapshots : pd.DatetimeIndex
        Target snapshots (e.g., 3H resolution).
    method : str, optional
        Resampling method:
        - "ffill": Forward fill - each MSV value applies until the next one.
        - "interpolate": Linear interpolation between marginal storage values.
        - "interpolate_period_end": Linear interpolation for quantities reported at
          the END of a snapshot's period (state of charge, store energy). Requires
          msv_weightings and target_weightings.
    msv_weightings : pd.Series or None, optional
        Snapshot weightings of MSV network, used by "interpolate_period_end"
        method to date its values to the end of their period.
    target_weightings : pd.Series or None, optional
        Snapshot weightings of target_snapshots, used by "interpolate_period_end" method.
    initial : pd.Series or None, optional
        Value at the start of the first period, used by "interpolate_period_end" method.
        Without this, the first period has no earlier value to interpolate from and is
        backward filled instead.

    Returns
    -------
    pd.DataFrame
        Resampled MSV data aligned to target_snapshots.
    """
    if method == "interpolate_period_end":
        # Re-date both indices to their period ends, interpolate, then date back
        msv_period_ends = msv.index + pd.to_timedelta(msv_weightings.values, unit="h")
        target_period_ends = target_snapshots + pd.to_timedelta(
            target_weightings.values, unit="h"
        )
        msv_dated = msv.set_axis(msv_period_ends)
        if initial is not None:
            # Value at the start of the first period, which has no earlier value
            msv_dated.loc[msv.index[0]] = initial
        msv_resampled = (
            msv_dated.reindex(msv_dated.index.union(target_period_ends))
            .interpolate(method="time")
            .reindex(target_period_ends)
            .set_axis(target_snapshots)
        )
    elif method == "interpolate":
        # Combine indices and interpolate
        combined_index = msv.index.union(target_snapshots).sort_values()
        msv_resampled = msv.reindex(combined_index).interpolate(method="time")
        msv_resampled = msv_resampled.reindex(target_snapshots)
    else:
        # Default: forward fill
        if method != "ffill":
            logger.warning(f"Unknown resample method '{method}', using 'ffill'")
        msv_resampled = msv.reindex(target_snapshots, method="ffill")

    # Fill any remaining NaNs at the start with backward fill
    msv_resampled = msv_resampled.bfill()

    return msv_resampled


def disable_volume_limits(n: pypsa.Network):
    """
    Disable annual volume limits (e_sum_min/e_sum_max) for generators and links.

    Components that had finite e_sum_min are tagged with has_volume_limit=True
    so that the rolling horizon solver can set per-window energy budgets from
    the perfect foresight dispatch stored in generators_t.p / links_t.p0.

    Parameters
    ----------
    n : pypsa.Network
        Network to modify.
    """
    for c in n.components[{"Generator", "Link"}]:
        has_e_sum_min = isfinite(c.static.get("e_sum_min", []))
        if has_e_sum_min.any():
            c.static["has_volume_limit"] = False
            c.static.loc[has_e_sum_min, "has_volume_limit"] = True
            c.static.loc[has_e_sum_min, "e_sum_min"] = -inf
            c.static.loc[has_e_sum_min, "e_sum_max"] = inf


def apply_msv_to_network(
    n: pypsa.Network,
    n_msv: pypsa.Network,
    excluded_carriers: list[str],
    resample_method: str = "ffill",
) -> None:
    """
    Apply marginal storage value as marginal_cost to all Store and
    StorageUnit components whose carrier is NOT in excluded_carriers.

    Parameters
    ----------
    n : pypsa.Network
        Target network (will be modified in place).
    n_msv : pypsa.Network
        Network with perfect foresight solution containing mu_energy_balance.
    excluded_carriers : list[str]
        Carriers that do not receive MSV, i.e. cyclic and pinned carriers.
    resample_method : str, optional
        Method for resampling MSV to target resolution. Default "ffill".
    """
    all_msv_carriers = [
        c
        for c in list(n.stores.carrier.unique())
        + list(n.storage_units.carrier.unique())
        if c not in excluded_carriers
    ]

    if not all_msv_carriers:
        return

    if n_msv.stores_t.mu_energy_balance.empty:
        logger.warning(
            "Network has no mu_energy_balance. "
            "Ensure extraction was solved with assign_all_duals=True."
        )
        return

    # Check if resampling is needed
    needs_resample = not n.snapshots.equals(n_msv.snapshots)

    for c in ["Store", "StorageUnit"]:
        # Filter to non-cyclic carriers
        s_i = n_msv.c[c].static[n_msv.c[c].static.carrier.isin(all_msv_carriers)].index
        if s_i.empty:
            continue
        # Get shadow prices
        msv = n_msv.c[c].dynamic["mu_energy_balance"][s_i]
        # Resample if needed
        if needs_resample:
            msv = resample_msv_to_target(msv, n.snapshots, method=resample_method)
        # Set shadow prices as marginal cost
        n.c[c].dynamic["marginal_cost"].loc[:, s_i] = msv


def apply_biomass_biogas_bus_marginal_prices(
    n: pypsa.Network,
    n_msv: pypsa.Network,
    carriers: list[str] = ["solid biomass", "biogas"],
    resample_method: str = "ffill",
):
    """
    Set biomass/biogas buses' marginal prices as the generators' marginal costs.

    For each biomass/biogas generator in the rolling horizon network:
    use the marginal price time series of its attached bus from the MSV network and
    set the marginal price as the generator's marginal cost.

    Parameters
    ----------
    n : pypsa.Network
        Target network.
    n_msv : pypsa.Network
        Solved MSV network containing bus marginal prices.
    carriers : list[str], optional
        Generator carriers to apply bus marginal prices to. Defaults to ["solid biomass", "biogas"].
    resample_method : str, optional
        Method for resampling MSV bus marginal prices to target resolution. Default "ffill".
    """
    if isinstance(carriers, str):
        carriers = [carriers]

    # Get bus marginal prices from MSV network
    msv_mp = n_msv.buses_t.marginal_price

    # Resample marginal prices if needed
    bus_mp = (
        msv_mp
        if n_msv.snapshots.equals(n.snapshots)
        else resample_msv_to_target(msv_mp, n.snapshots, method=resample_method)
    )

    # Get index of generators with target carriers
    gen_index = n.generators.index[n.generators.carrier.isin(carriers)]

    # Set marginal cost for each generator based on the marginal price of its bus
    for g in gen_index:
        bus = n.generators.at[g, "bus"]
        n.generators_t.marginal_cost[g] = bus_mp[bus].reindex(n.snapshots)


def set_initial_state_from_pf(
    n: pypsa.Network,
    n_msv: pypsa.Network,
    cyclic_carriers: list[str],
) -> None:
    """
    Set initial storage state from perfect foresight solution.

    For stores and storage units that are NOT in cyclic_carriers but WERE
    cyclic in the full-year optimisation, set their initial state of charge
    to the value at the last snapshot of the perfect foresight solution.

    Must be called BEFORE disable_store_cyclicity so that the original
    cyclicity flags are still available.

    Parameters
    ----------
    n : pypsa.Network
        Target network (will be modified in place).
    n_msv : pypsa.Network
        Network with perfect foresight solution.
    cyclic_carriers : list[str]
        Carriers that remain cyclic in rolling horizon windows.
    """
    # Stores: set e_initial for non-cyclic carriers that were cyclic
    if not n_msv.stores_t.e.empty:
        pf_e_final = n_msv.stores_t.e.iloc[-1]
        was_cyclic = n.stores["e_cyclic"]
        is_cyclic_carrier = n.stores["carrier"].isin(cyclic_carriers)
        needs_initial = was_cyclic & ~is_cyclic_carrier
        candidates = n.stores[needs_initial].index.intersection(pf_e_final.index)
        if len(candidates) > 0:
            n.stores.loc[candidates, "e_initial"] = pf_e_final.loc[candidates]

    # Storage units: set state_of_charge_initial for non-cyclic carriers
    if not n_msv.storage_units_t.state_of_charge.empty:
        pf_soc_final = n_msv.storage_units_t.state_of_charge.iloc[-1]
        was_cyclic_su = n.storage_units["cyclic_state_of_charge"]
        is_cyclic_carrier_su = n.storage_units["carrier"].isin(cyclic_carriers)
        needs_initial_su = was_cyclic_su & ~is_cyclic_carrier_su
        candidates_su = n.storage_units[needs_initial_su].index.intersection(
            pf_soc_final.index
        )
        if len(candidates_su) > 0:
            n.storage_units.loc[candidates_su, "state_of_charge_initial"] = (
                pf_soc_final.loc[candidates_su]
            )


KEEP_TYPES = {
    "primary_energy",
    "operational_limit",
    "transmission_volume_expansion_limit",
    "transmission_expansion_cost_limit",
    "tech_capacity_expansion_limit",
    "co2_atmosphere",
    "synfuel_domestic_share",
}


def resolve_global_constraint_treatment(
    global_constraints: pd.DataFrame, mapping: dict[str, str]
) -> pd.Series:
    """
    Resolve the treatment of each global constraint from name patterns.

    Parameters
    ----------
    global_constraints : pd.DataFrame
        Global constraints of the network.
    mapping : dict[str, str]
        Mapping from fnmatch name pattern to treatment ('keep', 'drop', 'budget'
        or 'price').

    Returns
    -------
    pd.Series
        Treatment per global constraint name.

    Raises
    ------
    ValueError
        If a global constraint matches no or several patterns, or if its type
        does not support the treatment.
    """
    matches = {
        name: [pattern for pattern in mapping if fnmatchcase(name, pattern)]
        for name in global_constraints.index
    }
    unmatched = [name for name, patterns in matches.items() if not patterns]
    ambiguous = {name: p for name, p in matches.items() if len(p) > 1}
    if unmatched or ambiguous:
        raise ValueError(
            "Every global constraint must match exactly one pattern in "
            f"`cba.global_constraints`. Unmatched: {unmatched}. Ambiguous: {ambiguous}."
        )
    treatment = pd.Series(
        {name: mapping[patterns[0]] for name, patterns in matches.items()},
        index=global_constraints.index,
        dtype=object,
    )

    supported = {
        "keep": KEEP_TYPES,
        "budget": set(GLOBAL_CONSTRAINT_LHS),
        "price": set(LINK_FLOW_COEFFICIENTS),
    }
    unsupported = {
        name: (treatment[name], glc_type)
        for name, glc_type in global_constraints.type.items()
        if treatment[name] in supported and glc_type not in supported[treatment[name]]
    }
    if unsupported:
        raise ValueError(
            f"Unsupported (treatment, type) for global constraints: {unsupported}. "
            f"'keep' supports {sorted(KEEP_TYPES)}, 'budget' supports "
            f"{sorted(GLOBAL_CONSTRAINT_LHS)}, 'price' supports "
            f"{sorted(LINK_FLOW_COEFFICIENTS)}."
        )
    return treatment


def budget_profiles(
    n: pypsa.Network, n_msv: pypsa.Network, names: pd.Index
) -> pd.DataFrame:
    """
    Compute the perfect foresight contribution per snapshot of `n` to the
    left-hand side of budget global constraints.

    The contributions are evaluated on the perfect foresight dispatch of
    `n_msv` and spread evenly over the snapshots of `n` they represent.

    Parameters
    ----------
    n : pypsa.Network
        Target network for rolling horizon.
    n_msv : pypsa.Network
        Network with perfect foresight solution and configuration attached as
        ``n_msv.config``.
    names : pd.Index
        Names of the budget global constraints.

    Returns
    -------
    pd.DataFrame
        Weighted contribution per snapshot of `n` (index) and constraint (columns).
    """
    p0 = n_msv.links_t.p0.reindex(columns=n_msv.links.index, fill_value=0.0)
    link_p = xr.DataArray(p0, dims=("snapshot", "name"))
    builders = GLOBAL_CONSTRAINT_LHS
    contributions = pd.DataFrame(
        {
            name: builders[n_msv.global_constraints.at[name, "type"]](
                n_msv, n_msv.snapshots, name, link_p
            ).to_pandas()
            for name in names
        },
        index=n_msv.snapshots,
    )
    rate = contributions.div(n_msv.snapshot_weightings.generators, axis=0)
    resampled = resample_msv_to_target(rate, n.snapshots, method="ffill")
    return resampled.mul(n.snapshot_weightings.generators, axis=0)


def apply_global_constraint_prices(
    n: pypsa.Network, n_msv: pypsa.Network, names: pd.Index
) -> None:
    """
    Charge the perfect foresight dual of global constraints as time-varying
    marginal cost of the links contributing to their left-hand side.

    For a constraint with dual ``mu`` and link coefficient ``a``, the link
    marginal cost is increased by ``-mu * a * w_generators / w_objective``,
    where ``w`` are the snapshot weightings of `n`, so that the objective
    contains ``-mu`` times the constraint left-hand side.

    Parameters
    ----------
    n : pypsa.Network
        Target network for rolling horizon (modified in place).
    n_msv : pypsa.Network
        Network with perfect foresight solution and configuration attached as
        ``n_msv.config``.
    names : pd.Index
        Names of the priced global constraints.
    """
    weight = n.snapshot_weightings.generators / n.snapshot_weightings.objective
    for name in names:
        glc = n_msv.global_constraints.loc[name]
        coefficient = LINK_FLOW_COEFFICIENTS[glc.type](n_msv)
        links = coefficient.index
        price = pd.DataFrame(
            outer(weight, -glc.mu * coefficient),
            index=n.snapshots,
            columns=links,
        )
        dense = n.get_switchable_as_dense("Link", "marginal_cost", inds=links)
        n.links_t.marginal_cost[links] = dense + price
        logger.info(f"Priced global constraint '{name}' at {-glc.mu:.2f}.")


def apply_global_constraint_treatment(
    n: pypsa.Network, n_msv: pypsa.Network, mapping: dict[str, str]
) -> None:
    """
    Apply the configured treatment to the global constraints of `n`.

    Removes 'drop' constraints and stores the perfect foresight budget profile
    of 'budget' constraints in ``n.meta["cba_budget"]`` as
    ``{name: {timestamp: value}}``, which `solve_cba_network` turns into one
    constraint per rolling horizon window. Removes 'price' constraints and
    charges their perfect foresight dual as link marginal cost. 'budget' and
    'price' constraints without contributing links are dropped, as in
    `solve_network`.

    Parameters
    ----------
    n : pypsa.Network
        Target network for rolling horizon (modified in place).
    n_msv : pypsa.Network
        Network with perfect foresight solution and configuration attached as
        ``n_msv.config``.
    mapping : dict[str, str]
        Mapping from fnmatch name pattern to treatment ('keep', 'drop', 'budget'
        or 'price').
    """
    treatment = resolve_global_constraint_treatment(n.global_constraints, mapping)
    glc_types = n.global_constraints.type
    empty = [
        name
        for name in treatment.index[treatment.isin(["budget", "price"])]
        if glc_types[name] in LINK_FLOW_COEFFICIENTS
        and LINK_FLOW_COEFFICIENTS[glc_types[name]](n_msv).empty
    ]
    if empty:
        logger.info(f"No contributing links, dropping global constraints {empty}.")
        treatment[empty] = "drop"
    profiles = budget_profiles(n, n_msv, treatment.index[treatment == "budget"])
    profiles.index = profiles.index.strftime("%Y-%m-%d %H:%M:%S")
    n.meta["cba_budget"] = profiles.to_dict()
    apply_global_constraint_prices(n, n_msv, treatment.index[treatment == "price"])
    n.remove("GlobalConstraint", treatment.index[treatment.isin(["drop", "price"])])
    logger.info(f"Global constraint treatment:\n{treatment.to_string()}")


def _perfect_foresight_levels(
    n: pypsa.Network,
    n_msv: pypsa.Network,
    levels: pd.DataFrame,
    initial: pd.Series,
) -> pd.DataFrame:
    if n.snapshots.equals(n_msv.snapshots):
        return levels
    # A level is reported at the END of a snapshot's period,
    # so re-date both indices to those period ends before interpolating between them.
    return resample_msv_to_target(
        levels,
        n.snapshots,
        method="interpolate_period_end",
        msv_weightings=n_msv.snapshot_weightings.stores,
        target_weightings=n.snapshot_weightings.stores,
        initial=initial,
    )


def fix_reservoir_soc_at_boundaries(
    n: pypsa.Network,
    n_msv: pypsa.Network,
    carriers: list[str],
    horizon: int = 168,
    overlap: int = 1,
) -> None:
    """
    Fix reservoir levels at rolling horizon window boundaries.

    In each window except the last, pins the store level at the snapshot just
    before the next window start to the perfect foresight level.
    `optimize_with_rolling_horizon` hands this level to the next window as its
    `e_initial`. With `overlap = 0` the pinned snapshot is the window's last snapshot,
    otherwise it lies `overlap` snapshots before the window's end. The last
    snapshot of the year is pinned as well, unless it starts a window. All
    other snapshots stay unconstrained. Levels are pinned via e_min_pu and
    e_max_pu, clipped into their existing bounds.

    Must be called AFTER set_initial_state_from_pf, whose e_initial seeds the
    interpolation of the first period.

    Parameters
    ----------
    n : pypsa.Network
        Target network for rolling horizon (will be modified in place).
    n_msv : pypsa.Network
        Network with perfect foresight solution.
    carriers : list[str]
        Store carriers to fix.
    horizon : int
        Number of snapshots per rolling horizon window. Default 168 (one week at 1H).
    overlap : int
        Number of overlapping snapshots between consecutive windows. Default 1.
    """
    stores_i = n.stores.index[n.stores.carrier.isin(carriers)]

    # Hand-over snapshots of optimize_with_rolling_horizon, plus the year-end level
    n_sns = len(n.snapshots)
    step = horizon - overlap
    pinned = [start - 1 for start in range(step, n_sns, step)]
    if (n_sns - 1) % step:
        pinned.append(n_sns - 1)
    boundary_snapshots = n.snapshots[pinned]

    e = _perfect_foresight_levels(
        n, n_msv, n_msv.stores_t.e[stores_i], n.stores.e_initial[stores_i]
    )
    e_min_pu = n.get_switchable_as_dense("Store", "e_min_pu", inds=stores_i)
    e_max_pu = n.get_switchable_as_dense("Store", "e_max_pu", inds=stores_i)
    pinned = (
        e.loc[boundary_snapshots]
        .div(n.stores.e_nom[stores_i])
        .clip(
            lower=e_min_pu.loc[boundary_snapshots],
            upper=e_max_pu.loc[boundary_snapshots],
        )
    )
    e_min_pu.loc[boundary_snapshots] = pinned
    e_max_pu.loc[boundary_snapshots] = pinned
    n.stores_t.e_min_pu[stores_i] = e_min_pu
    n.stores_t.e_max_pu[stores_i] = e_max_pu


if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake(
            "prepare_rolling_horizon",
            horizon="2030",
            run="NT",
            configfiles=["config/config.tyndp.yaml"],
        )

    configure_logging(snakemake)
    set_scenario_config(snakemake)

    # Load the reference network (already has fixed capacities and hurdle costs)
    n = pypsa.Network(snakemake.input.network)

    # Get storage carrier settings from config
    cyclic_carriers = snakemake.params.get("cyclic_carriers", [])
    soc_boundary_carriers = snakemake.params.get("soc_boundary_carriers", [])

    unknown_carrier = set(cyclic_carriers) - set(
        n.stores.carrier.tolist() + n.storage_units.carrier.tolist()
    )
    if unknown_carrier:
        raise ValueError(
            f"Carriers {sorted(unknown_carrier)} in cba.storage.cyclic_carriers do not match any store or storage unit."
        )
    unknown_store_carrier = set(soc_boundary_carriers) - set(n.stores.carrier)
    if unknown_store_carrier:
        raise ValueError(
            f"Carriers {sorted(unknown_store_carrier)} in cba.storage.soc_boundary_carriers do not match any store."
        )

    # Load perfect foresight network
    n_msv = pypsa.Network(snakemake.input.network_msv)
    resample_method = snakemake.params.get("msv_resample_method", "ffill")

    # Set initial state from perfect foresight BEFORE disabling cyclicity
    # (needs original e_cyclic / cyclic_state_of_charge flags)
    set_initial_state_from_pf(n, n_msv, cyclic_carriers)

    # Disable cyclicity (cyclic_carriers remain cyclic)
    disable_store_cyclicity(n, cyclic_carriers=cyclic_carriers)

    # Keep, drop, budget or price global constraints
    n_msv.config = snakemake.config
    apply_global_constraint_treatment(n, n_msv, snakemake.params.global_constraints)

    # Disable volume limits
    disable_volume_limits(n)

    # Apply marginal storage value to all carriers that are neither cyclic nor pinned
    apply_msv_to_network(
        n, n_msv, cyclic_carriers + soc_boundary_carriers, resample_method
    )

    # Add bus marginal prices to the marginal costs of the biomass/biogas generators
    apply_biomass_biogas_bus_marginal_prices(n, n_msv, resample_method=resample_method)

    # Fix reservoir levels at window boundaries from perfect foresight
    fix_reservoir_soc_at_boundaries(
        n,
        n_msv,
        carriers=soc_boundary_carriers,
        horizon=snakemake.params.rh_horizon,
        overlap=snakemake.params.rh_overlap,
    )

    # Save prepared network
    n.export_to_netcdf(snakemake.output.network)
