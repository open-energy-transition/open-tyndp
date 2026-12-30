# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT
"""
Extract marginal storage values via perfect foresight optimization.

Solves the reference network with perfect foresight (full year) to extract
shadow prices from store energy balance constraints. These values capture
the future value of stored energy and guide seasonal storage dispatch in
rolling horizon optimization.

**Inputs**

- `resources/cba/networks/reference_{horizon}.nc`: Reference network
- `resources/cba/msv_snapshot_weightings_{horizon}.csv`: Snapshot weightings (optional)
- `resources/hydro_constraints_energy_tyndp_{horizon}.csv`: Weekly hydro turbine energy limits (optional)

**Outputs**

- `resources/cba/networks/msv_{horizon}.nc`: Network with marginal storage values in stores_t.mu_energy_balance
"""

import copy
import logging
from math import isfinite

import pypsa
from snakemake.utils import update_config

from scripts._benchmark import memory_logger
from scripts._helpers import (
    configure_logging,
    get_temporal_resolution,
    set_scenario_config,
)
from scripts.prepare_sector_network import set_temporal_aggregation
from scripts.sb._helpers import get_version
from scripts.solve_network import (
    collect_kwargs,
    drop_zero_hydro_slack,
    extra_functionality,
    prepare_network,
)

logger = logging.getLogger(__name__)


if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake(
            "solve_cba_msv_extraction",
            horizon="2030",
            run="NT",
            configfiles=["config/config.tyndp.yaml"],
        )

    configure_logging(snakemake)
    set_scenario_config(snakemake)

    imports = snakemake.config["sector"]["imports"]
    if imports["enable"] and isfinite(imports["limit"]):
        raise ValueError(
            "`sector.imports.limit` must be infinite for CBA, as the annual import "
            "limit cannot be applied per rolling horizon window."
        )

    # Load base network
    n = pypsa.Network(snakemake.input.network)

    # Optional: resample to coarser resolution for faster solve
    msv_resolution = snakemake.params.msv_resolution
    snapshot_weightings = snakemake.input.get("snapshot_weightings", None)
    if get_temporal_resolution(msv_resolution):
        n = set_temporal_aggregation(n, msv_resolution, snapshot_weightings)

    # Merge CBA-specific solving overrides into the global solving config
    solving = copy.deepcopy(snakemake.params.get("solving", {}))
    cba_solving = snakemake.params.get("cba_solving", {})
    update_config(solving, cba_solving)

    solver_name = solving.get("solver", {}).get("name", "highs")
    solver_options_key = solving.get("solver", {}).get("options", "highs-default")
    solver_log = getattr(snakemake.log, "solver", None)

    # Prepare network (e.g., load shedding setup)
    solve_opts = solving.get("options", {})
    # Normalize load_shedding: allow bool or dict
    if isinstance(solve_opts.get("load_shedding"), bool):
        solve_opts["load_shedding"] = {"enable": solve_opts["load_shedding"]}
    prepare_network(
        n,
        solve_opts=solve_opts,
        foresight="overnight",
        planning_horizons=snakemake.wildcards.get("horizon", None),
        co2_sequestration_potential=None,
        limit_max_growth=None,
        config=snakemake.config,
    )

    if solver_log:
        with open(solver_log, "a") as f:
            print(
                f"Starting MSV extraction solve with solver={solver_name} "
                f"options={solver_options_key}",
                file=f,
            )

    # Solve with perfect foresight (full year, single optimization).
    # Assign_all_duals=True ensures we get mu_energy_balance.
    # Use solve_model with log_fn so detailed solver output lands in *_solver.log.
    with memory_logger(
        filename=getattr(snakemake.log, "memory", None), interval=30
    ) as mem:
        model_kwargs, solve_kwargs = collect_kwargs(
            snakemake.config,
            solving,
            snakemake.wildcards.get("horizon", None),
            log_fn=solver_log,
            mode="single",
        )
        if cba_solving.get("options", {}).get("assign_all_duals") is False:
            raise ValueError(
                "`cba.msv_extraction.solving.options.assign_all_duals` cannot be "
                "false because MSV extraction requires dual values."
            )
        solve_kwargs["assign_all_duals"] = True

        n.config = copy.deepcopy(snakemake.config)
        cba_dsr = snakemake.config["cba"]["constrain_dsr"]
        n.config["electricity"]["constrain_dsr"] = cba_dsr
        n.params = snakemake.params
        n.optimize.create_model(**model_kwargs)
        extra_functionality(
            n,
            n.snapshots,
            planning_horizons=snakemake.wildcards.horizon,
            snakemake=snakemake,
        )
        status, termination_condition = n.optimize.solve_model(**solve_kwargs)

    if status != "ok":
        logger.error(f"Extraction solve failed: {termination_condition}")
        if solver_log:
            with open(solver_log, "a") as f:
                print(
                    f"MSV extraction solve failed: {status} / {termination_condition}",
                    file=f,
                )
        # if the solver is gurobi, print infeasibilities using n.model.print_infeasibilities()
        if solving.get("solver", {}).get("name", "") == "gurobi":
            n.model.print_infeasibilities()
        raise RuntimeError(f"Extraction solve failed: {termination_condition}")

    logger.info(f"Extraction solve completed: {termination_condition}")
    logger.info(f"Maximum memory usage: {mem.mem_usage}")
    if solver_log:
        with open(solver_log, "a") as f:
            print(
                f"MSV extraction solve completed: {status} / {termination_condition}",
                file=f,
            )

    drop_zero_hydro_slack(n)

    # Assign meta data to network
    n.meta = dict(
        snakemake.config,
        **dict(wildcards=dict(snakemake.wildcards)),
        version_commit=get_version(),
    )
    # Save network with marginal storage values
    n.export_to_netcdf(snakemake.output.network)
