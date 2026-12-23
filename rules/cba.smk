# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT
#

import os

import pandas as pd

from scripts.cba._helpers import REFERENCE_HORIZONS, filter_projects_by_specs
from scripts._helpers import get_temporal_resolution
from shutil import unpack_archive, copy2
from snakemake.iocontainers import Wildcards
from packaging.version import Version


wildcard_constraints:
    cba_project=r"(s|t)\d+",
    run="(?!None)[-a-zA-Z0-9.]+(/[0-9]{4}/ws[0-9]{3})?",  # Disallow None as a run wildcard


# Retrieve
##########

if (CBA_PROJECTS_DATASET := dataset_version("tyndp_cba_projects"))[
    "source"
] in ARCHIVE_SOURCES:

    rule retrieve_tyndp_cba_projects:
        input:
            zip_file=storage(CBA_PROJECTS_DATASET["url"]),
        output:
            dir=directory(CBA_PROJECTS_DATASET["folder"]),
        log:
            "logs/retrieve_tyndp_cba_projects.log",
        run:
            copy2(input["zip_file"], output["dir"] + ".zip")
            unpack_archive(output["dir"] + ".zip", output["dir"])
            os.remove(output["dir"] + ".zip")


def project_codes(projects: pd.DataFrame) -> list[str]:
    """Return unique project codes (e.g. 't1', 's1001') from a methods table with project_id/project_type columns."""
    projects = projects[["project_id", "project_type"]].drop_duplicates()
    return list(
        projects["project_type"].map({"storage": "s", "transmission": "t"})
        + projects["project_id"].astype(str)
    )


if presolved_runs := runs_with("cba", "cba_scenario_input", "use_presolved"):
    raise ValueError(
        f"`cba: cba_scenario_input: use_presolved` is enabled for {presolved_runs}, but the "
        "pre-solved networks provide one weather scenario per planning horizon only and "
        "cannot serve the weather-scenario runs."
    )


def warn_soc_boundary_projects_not_assessed() -> None:
    """Warn about projects in `cba.storage.soc_boundary_projects` that are not in `cba.projects`."""
    for run in BASE_RUNS:
        w = run_wildcards(run)
        settings = config_provider("cba", "storage", "soc_boundary_projects")(w)
        if not settings["enable"] or settings["projects"] == "all":
            continue
        listed = settings["projects"]
        selected = filter_projects_by_specs(
            listed, config_provider("cba", "projects")(w)
        )
        if not_assessed := [p for p in listed if p not in selected]:
            logger.warning(
                f"Run {run}: {', '.join(not_assessed)} in `cba: storage: soc_boundary_projects` "
                "are not in `cba: projects`, so they are not assessed."
            )


warn_soc_boundary_projects_not_assessed()


def cba_horizons(w: Wildcards) -> list[int]:
    """Return the CBA planning horizons that are planning horizons of the `run` wildcard."""
    horizons = config_provider("planning_horizons")(w)
    return [h for h in config_provider("cba", "planning_horizons")(w) if h in horizons]


def cba_projects(w: Wildcards, horizon: int) -> list[str]:
    """Return the CBA projects of the `run` wildcard assessed at `horizon`, filtered by `cba.projects` over all horizons."""
    methods = checkpoints.clean_projects.get(run=parent_run(w.run)).output.methods
    projects = pd.read_csv(methods)
    selected = filter_projects_by_specs(
        project_codes(projects), config_provider("cba", "projects")(w)
    )
    assessed = set(project_codes(projects.query("planning_horizon == @horizon")))
    return [p for p in selected if p in assessed]


def indicators_file(run: str, cba_project: str, horizon: int | str) -> str:
    """Return the indicators of `cba_project` in `run`, weighted over the weather-scenario runs for a parent."""
    if is_parent(run):
        fn = rules.weight_indicators.output.indicators
    else:
        fn = rules.make_indicators.output.indicators
    return expand(fn, run=run, cba_project=cba_project, horizon=horizon)[0]


def project_indicators(w: Wildcards) -> str:
    """Return the indicators of the `cba_project` wildcard of the run at the `horizon` wildcard."""
    return indicators_file(w.run, w.cba_project, w.horizon)


# Build MSV
############


# read in transmission and storage projects from excel sheets
#
checkpoint clean_projects:
    input:
        transmission=rules.retrieve_tyndp_2026_cba.output.transmission,
        storage=rules.retrieve_tyndp_2026_cba.output.storage,
        buses=rules.retrieve_tyndp_2026.output.nodes,
        elec_reference_grid=rules.retrieve_tyndp_2026_cba.output.elec_reference_grid,
        carrier_mapping="data/tyndp_technology_map.csv",
        cba_transmission_project_corrections="data/cba/cba_transmission_project_corrections.csv",
        cba_reference_grid_corrections="data/cba/cba_reference_grid_corrections.csv",
        cba_storage_project_corrections="data/cba/cba_storage_project_corrections.csv",
        cba_projects_skipped="data/cba/cba_projects_skipped.csv",
        custom_transmission="data/cba/custom_projects/transmission_projects.csv",
        custom_generators_static="data/cba/custom_projects/generators_static.csv",
        custom_generators_dynamic="data/cba/custom_projects/generators_dynamic.csv",
    output:
        transmission_projects=resources("cba/transmission_projects.csv"),
        storage_projects=resources("cba/storage_projects.csv"),
        methods=resources("cba/cba_project_methods.csv"),
        not_assessed=resources("cba/cba_projects_not_assessed.csv"),
        generator_projects_static=resources("cba/generator_projects_static.csv"),
        generator_projects_dynamic=resources("cba/generator_projects_dynamic.csv"),
    log:
        logs("cba/clean_projects.log"),
    benchmark:
        benchmarks("performances/cba/clean_projects")
    params:
        planning_horizons=config_provider("cba", "planning_horizons"),
        storage_default_lifetime=config_provider("cba", "storage", "default_lifetime"),
        snapshots=config_provider("snapshots"),
    script:
        scripts("cba/clean_projects.py")


rule clean_tyndp_indicators:
    input:
        dir=rules.retrieve_tyndp_cba_projects.output.dir,
    output:
        indicators=resources("cba/tyndp_indicators.csv"),
        readme=resources("cba/tyndp_indicators_name_unit.csv"),
    log:
        logs("cba/clean_tyndp_indicators.log"),
    benchmark:
        benchmarks("performances/cba/clean_tyndp_indicators")
    params:
        planning_horizons=config_provider("cba", "planning_horizons"),
    script:
        scripts("cba/clean_tyndp_indicators.py")


def get_presolved_sb_version(w) -> str:
    sb_version = config_provider("cba", "cba_scenario_input", "sb_version")(w)
    if sb_version is None:
        version = PRESOLVED_NETWORKS_DATASET["version"]
    else:
        version = dataset_version("open_tyndp_prelim", version=sb_version)["version"]
    if Version(version) < Version("0.11"):
        raise ValueError(
            f"Pre-solved SB networks of version '{version}' are not compatible with "
            "the 2026 cycle CBA. They model `hydro-reservoir` and `hydro-pondage` as "
            "StorageUnits or belong to the TYNDP 2024 cycle. Use version '0.11' or later."
        )
    return version


def input_sb_network(w):
    if config_provider("cba", "cba_scenario_input", "use_presolved", default=False)(w):
        return presolved_network(get_presolved_sb_version(w), w.horizon)
    return RESULTS + "networks/solved_{horizon}.nc"


# Simplify scenario building network for CBA
# Fixes capacities, adds hurdle costs, extends primary fuel sources, disables volume limits
rule simplify_sb_network:
    input:
        network=input_sb_network,
    output:
        network=resources("cba/networks/simple_{horizon}.nc"),
    log:
        logs("cba/simplify_sb_network_{horizon}.log"),
    benchmark:
        benchmarks("performances/cba/simplify_sb_network_{horizon}")
    params:
        tyndp_conventional_carriers=config_provider(
            "electricity", "tyndp_conventional_carriers"
        ),
        hurdle_costs=config_provider("hurdle_costs"),
    script:
        scripts("cba/simplify_sb_network.py")


CBA_MARKET_OUTPUTS_MIN_VERSION = "2026-12-18"


def market_model_corrections(w: Wildcards) -> list[str]:
    """Return the SB to CBA market model corrections of the run, if enabled for the NT scenario and the data bundle has market model outputs."""
    if not (
        config_provider("cba", "market_model_corrections", "enable")(w)
        and config_provider("tyndp_scenario")(w) == "NT"
        and TYNDP_2026_DATASET["version"] >= CBA_MARKET_OUTPUTS_MIN_VERSION
    ):
        return []
    return rules.build_sb_to_cba_corrections.output.corrections


def market_model_profiles(w: Wildcards) -> list[str]:
    """Return the `p_max_pu` profiles of the market model corrections of the run, if enabled."""
    if not market_model_corrections(w):
        return []
    return rules.build_sb_to_cba_corrections.output.profiles


rule clean_tyndp_cba_market_outputs:
    input:
        market_outputs=rules.retrieve_tyndp_2026.output.cba_market_outputs,
    output:
        market_outputs=resources("cba/market_outputs_{horizon}.csv"),
        market_profiles=resources("cba/market_profiles_{horizon}.csv"),
    log:
        logs("cba/clean_tyndp_cba_market_outputs_{horizon}.log"),
    benchmark:
        benchmarks("performances/cba/clean_tyndp_cba_market_outputs_{horizon}")
    params:
        wscenario=weather_scenario,
    script:
        scripts("cba/clean_tyndp_cba_market_outputs.py")


# Compare the SB network with the CBA market model and derive the corrections
rule build_sb_to_cba_corrections:
    input:
        network=rules.simplify_sb_network.output.network,
        market_outputs=rules.clean_tyndp_cba_market_outputs.output.market_outputs,
        market_profiles=rules.clean_tyndp_cba_market_outputs.output.market_profiles,
        technology_map="data/tyndp_technology_map.csv",
    output:
        corrections=resources("cba/sb_to_cba_corrections_{horizon}.xlsx"),
        profiles=resources("cba/sb_to_cba_profiles_{horizon}.csv"),
    log:
        logs("cba/build_sb_to_cba_corrections_{horizon}.log"),
    benchmark:
        benchmarks("performances/cba/build_sb_to_cba_corrections_{horizon}")
    params:
        tolerance=config_provider("cba", "market_model_corrections", "tolerance"),
        must_run_penalty=config_provider(
            "cba", "market_model_corrections", "must_run_penalty"
        ),
    script:
        scripts("cba/build_sb_to_cba_corrections.py")


# Adjustments from the SB network to the CBA reference network of a given planning
# horizon: reference grid and, where available, market model corrections
rule fix_reference_sb_to_cba:
    input:
        elec_reference_grid_cba=rules.retrieve_tyndp_2026_cba.output.elec_reference_grid,
        elec_reference_grid_sb=rules.retrieve_tyndp_2026.output.elec_reference_grid,
        cba_reference_grid_corrections="data/cba/cba_reference_grid_corrections.csv",
        sb_to_cba_corrections=market_model_corrections,
    output:
        adjustments=resources("cba/reference_sb_to_cba_{horizon}.csv"),
    log:
        logs("cba/fix_reference_sb_to_cba_{horizon}.log"),
    benchmark:
        benchmarks("performances/cba/fix_reference_sb_to_cba_{horizon}")
    script:
        scripts("cba/fix_reference_sb_to_cba.py")


# Build reference network
# Ensures MSV extraction and rolling horizon use the same baseline
rule prepare_reference:
    input:
        network=rules.simplify_sb_network.output.network,
        adjustments=rules.fix_reference_sb_to_cba.output.adjustments,
        profiles=market_model_profiles,
    output:
        network=resources("cba/networks/reference_{horizon}.nc"),
    log:
        logs("cba/prepare_reference_{horizon}.log"),
    benchmark:
        benchmarks("performances/cba/prepare_reference_{horizon}")
    script:
        scripts("cba/prepare_reference.py")


# Generate snapshot weightings for MSV extraction temporal aggregation
rule build_msv_snapshot_weightings:
    input:
        network=rules.prepare_reference.output.network,
    output:
        snapshot_weightings=resources("cba/msv_snapshot_weightings_{horizon}.csv"),
    log:
        logs("cba/build_msv_snapshot_weightings_{horizon}.log"),
    benchmark:
        benchmarks("performances/cba/build_msv_snapshot_weightings_{horizon}")
    params:
        msv_resolution=config_provider("cba", "msv_extraction", "resolution"),
        drop_leap_day=config_provider("enable", "drop_leap_day"),
    script:
        scripts("cba/build_msv_snapshot_weightings.py")


def input_msv_snapshot_weightings(w):
    """Return snapshot weightings file only if MSV resolution requires it."""
    resolution = get_temporal_resolution(
        config_provider("cba", "msv_extraction", "resolution")(w)
    )
    if resolution and resolution[0] == "averaging":
        return rules.build_msv_snapshot_weightings.output.snapshot_weightings
    return []


def input_soc_boundary_network(w):
    """Return the full-year optimisation of the storage project, if its level is pinned at window boundaries."""
    settings = config_provider("cba", "storage", "soc_boundary_projects")(w)
    if not settings["enable"] or not w.cba_project.startswith("s"):
        return []
    storage_projects = pd.read_csv(
        checkpoints.clean_projects.get(run=parent_run(w.run)).output.storage_projects
    )
    carrier = storage_projects.loc[
        storage_projects["project_id"] == int(w.cba_project[1:]), "carrier"
    ].iloc[0]
    is_cyclic = carrier in config_provider("cba", "storage", "cyclic_carriers")(w)
    if settings["projects"] == "all":
        if is_cyclic:
            return []
    elif w.cba_project not in settings["projects"]:
        return []
    elif is_cyclic:
        raise ValueError(
            f"Storage project {w.cba_project} in `cba: storage: soc_boundary_projects` "
            f"has carrier {carrier}, which is in `cba: storage: cyclic_carriers`."
        )
    return rules.solve_soc_boundary_project.output.network


# Extract marginal storage values via perfect foresight solve (full year with cyclicity enabled)
rule solve_cba_msv_extraction:
    input:
        network=rules.prepare_reference.output.network,
        snapshot_weightings=input_msv_snapshot_weightings,
        hydro_constraints_energy=input_hydro_constraints_energy,
    output:
        network=resources("cba/networks/msv_{horizon}.nc"),
    log:
        solver=RESULTS + "logs/cba/msv/{horizon}_solver.log",
        memory=RESULTS + "logs/cba/msv/{horizon}_memory.log",
        python=RESULTS + "logs/cba/msv/{horizon}_python.log",
    benchmark:
        RESULTS + "benchmarks/performances/cba/msv/{horizon}"
    threads: msv_solver_threads
    resources:
        mem_mb=config_provider("cba", "msv_extraction", "solving", "mem_mb"),
        runtime=config_provider("cba", "msv_extraction", "solving", "runtime"),
    params:
        solving=config_provider("solving"),
        cba_solving=config_provider("cba", "msv_extraction", "solving"),
        msv_resolution=config_provider("cba", "msv_extraction", "resolution"),
        custom_extra_functionality=None,
    script:
        scripts("cba/solve_cba_msv_extraction.py")


# Build rolling horizon
#######################


# Prepare network for rolling horizon: disable seasonal cyclicity, apply marginal storage value
rule prepare_rolling_horizon:
    input:
        network=rules.prepare_reference.output.network,
        network_msv=rules.solve_cba_msv_extraction.output.network,
    output:
        network=resources("cba/networks/rl_{horizon}.nc"),
    log:
        logs("cba/prepare_rolling_horizon_{horizon}.log"),
    benchmark:
        benchmarks("performances/cba/prepare_rolling_horizon_{horizon}")
    params:
        cyclic_carriers=config_provider("cba", "storage", "cyclic_carriers"),
        soc_boundary_carriers=config_provider("cba", "storage", "soc_boundary_carriers"),
        msv_resample_method=config_provider("cba", "msv_extraction", "resample_method"),
        rh_horizon=config_provider("cba", "solving", "horizon"),
        rh_overlap=config_provider("cba", "solving", "overlap"),
        global_constraints=config_provider("cba", "global_constraints"),
    script:
        scripts("cba/prepare_rolling_horizon.py")


# add or remove the cba project based on assigned method
rule prepare_project:
    input:
        network=rules.prepare_rolling_horizon.output.network,
        transmission_projects=from_parent(
            rules.clean_projects.output.transmission_projects
        ),
        storage_projects=from_parent(rules.clean_projects.output.storage_projects),
        generator_projects_static=from_parent(
            rules.clean_projects.output.generator_projects_static
        ),
        generator_projects_dynamic=from_parent(
            rules.clean_projects.output.generator_projects_dynamic
        ),
        methods=from_parent(rules.clean_projects.output.methods),
        costs=from_parent(resources("costs_{horizon}_processed.csv")),
        elec_reference_grid=rules.retrieve_tyndp_2026_cba.output.elec_reference_grid,
        cba_reference_grid_corrections="data/cba/cba_reference_grid_corrections.csv",
        network_soc_boundary=input_soc_boundary_network,
    output:
        network=temp(resources("cba/networks/project_{cba_project}_{horizon}.nc")),
    log:
        logs("cba/prepare_project_{cba_project}_{horizon}.log"),
    benchmark:
        benchmarks("performances/cba/prepare_project_{cba_project}_{horizon}")
    params:
        hurdle_costs=config_provider("hurdle_costs"),
        tech_colors=config_provider("plotting", "tech_colors"),
        storage_discount_rate=config_provider("cba", "storage", "discount_rate"),
        negative_toot_capacity=config_provider("cba", "negative_toot_capacity"),
        rh_horizon=config_provider("cba", "solving", "horizon"),
        rh_overlap=config_provider("cba", "solving", "overlap"),
    script:
        scripts("cba/prepare_project.py")


# Add the storage project to the reference network for its full-year optimisation
use rule prepare_project as prepare_soc_boundary_project with:
    input:
        network=rules.prepare_reference.output.network,
        transmission_projects=from_parent(
            rules.clean_projects.output.transmission_projects
        ),
        storage_projects=from_parent(rules.clean_projects.output.storage_projects),
        generator_projects_static=from_parent(
            rules.clean_projects.output.generator_projects_static
        ),
        generator_projects_dynamic=from_parent(
            rules.clean_projects.output.generator_projects_dynamic
        ),
        methods=from_parent(rules.clean_projects.output.methods),
        costs=from_parent(resources("costs_{horizon}_processed.csv")),
        elec_reference_grid=rules.retrieve_tyndp_2026_cba.output.elec_reference_grid,
        cba_reference_grid_corrections="data/cba/cba_reference_grid_corrections.csv",
    output:
        network=temp(
            resources("cba/networks/soc_boundary_project_{cba_project}_{horizon}.nc")
        ),
    log:
        logs("cba/prepare_soc_boundary_project_{cba_project}_{horizon}.log"),
    benchmark:
        benchmarks(
            "performances/cba/prepare_soc_boundary_project_{cba_project}_{horizon}"
        )


# Full-year optimisation with the storage project, whose levels are pinned at window boundaries
use rule solve_cba_msv_extraction as solve_soc_boundary_project with:
    input:
        network=rules.prepare_soc_boundary_project.output.network,
        snapshot_weightings=input_msv_snapshot_weightings,
        hydro_constraints_energy=input_hydro_constraints_energy,
    output:
        network=resources("cba/networks/msv_project_{cba_project}_{horizon}.nc"),
    log:
        solver=RESULTS + "logs/cba/msv/project_{cba_project}_{horizon}_solver.log",
        memory=RESULTS + "logs/cba/msv/project_{cba_project}_{horizon}_memory.log",
        python=RESULTS + "logs/cba/msv/project_{cba_project}_{horizon}_python.log",
    benchmark:
        RESULTS + "benchmarks/performances/cba/msv/project_{cba_project}_{horizon}"


# Solve reference network with rolling horizon (MSV already applied)
rule solve_cba_reference_network:
    input:
        network=rules.prepare_rolling_horizon.output.network,
    output:
        network=RESULTS + "cba/networks/reference_{horizon}.nc",
    log:
        solver=RESULTS + "logs/cba/reference/reference_{horizon}_solver.log",
        memory=RESULTS + "logs/cba/reference/reference_{horizon}_memory.log",
        python=RESULTS + "logs/cba/reference/reference_{horizon}_python.log",
    benchmark:
        RESULTS + "benchmarks/performances/cba/reference/reference_{horizon}"
    threads: 1
    resources:
        mem_mb=config_provider("cba", "solving", "mem_mb"),
        runtime=config_provider("cba", "solving", "runtime"),
    params:
        solving=config_provider("solving"),
        cba_solving=config_provider("cba", "solving"),
        foresight=config_provider("foresight"),
        custom_extra_functionality=None,
    script:
        scripts("cba/solve_cba_network.py")


# Solve TOOT/PINT project network with rolling horizon
rule solve_cba_network:
    input:
        network=resources("cba/networks/project_{cba_project}_{horizon}.nc"),
    output:
        network=RESULTS + "cba/networks/project_{cba_project}_{horizon}.nc",
    log:
        solver=RESULTS + "logs/cba/projects/project_{cba_project}_{horizon}_solver.log",
        memory=RESULTS + "logs/cba/projects/project_{cba_project}_{horizon}_memory.log",
        python=RESULTS + "logs/cba/projects/project_{cba_project}_{horizon}_python.log",
    benchmark:
        RESULTS + "benchmarks/performances/cba/projects/project_{cba_project}_{horizon}"
    threads: 1
    resources:
        mem_mb=config_provider("cba", "solving", "mem_mb"),
        runtime=config_provider("cba", "solving", "runtime"),
    params:
        solving=config_provider("solving"),
        cba_solving=config_provider("cba", "solving"),
        foresight=config_provider("foresight"),
        custom_extra_functionality=None,
    script:
        scripts("cba/solve_cba_network.py")


# Postprocess
##############


# Compute CBA indicators comparing reference and project networks
rule make_indicators:
    input:
        reference=RESULTS + "cba/networks/reference_{horizon}.nc",
        project=RESULTS + "cba/networks/project_{cba_project}_{horizon}.nc",
        non_co2_emissions="data/cba/a.3_non-co2-emissions.csv",
        benchmark=from_parent(rules.clean_tyndp_indicators.output.indicators),
        methods=from_parent(rules.clean_projects.output.methods),
        storage_projects=from_parent(rules.clean_projects.output.storage_projects),
        costs=from_parent(resources("costs_{horizon}_processed.csv")),
    output:
        indicators=RESULTS + "cba/results/{horizon}/project_{cba_project}_{horizon}.csv",
    log:
        logs("cba/make_indicators_{cba_project}_{horizon}.log"),
    benchmark:
        benchmarks("performances/cba/make_indicators_{cba_project}_{horizon}")
    params:
        remove_noisy_costs=config_provider("cba", "remove_noisy_costs"),
        co2_societal_cost=config_provider("cba", "co2_societal_cost"),
        tyndp_renewable_carriers=config_provider(
            "electricity", "tyndp_renewable_carriers"
        ),
        tyndp_conventional_carriers=config_provider(
            "electricity", "tyndp_conventional_carriers"
        ),
        tyndp_scenario=config_provider("tyndp_scenario"),
        coincident_peak_share=config_provider("cba", "storage", "coincident_peak_share"),
        grid_incremental_investment=config_provider(
            "cba", "storage", "grid_incremental_investment"
        ),
        grid_lifetime=config_provider("cba", "storage", "grid_lifetime"),
        peak_hours=config_provider("cba", "storage", "peak_hours"),
        discount_rate=config_provider("cba", "storage", "discount_rate"),
        wscenario=weather_scenario,
        capacity_credit=config_provider("cba", "storage", "capacity_credit"),
        peaker_technology=config_provider("cba", "storage", "peaker_technology"),
        peaker_annualised_cost=config_provider(
            "cba", "storage", "peaker_annualised_cost"
        ),
    script:
        scripts("cba/make_indicators.py")


rule weight_indicators:
    input:
        indicators=lambda w: expand(
            rules.make_indicators.output.indicators,
            run=horizon_runs(w),
            cba_project=w.cba_project,
            horizon=w.horizon,
        ),
    output:
        indicators=RESULTS
        + "cba/results/{horizon}/weighted/project_{cba_project}_{horizon}.csv",
    log:
        logs("cba/weight_indicators_{cba_project}_{horizon}.log"),
    benchmark:
        benchmarks("performances/cba/weight_indicators_{cba_project}_{horizon}")
    threads: 1
    resources:
        mem_mb=2000,
    params:
        weights=lambda w: horizon_weights(w).tolist(),
    script:
        scripts("cba/weight_indicators.py")


def input_indicators(w):
    """Return the indicators of all CBA projects of the run at the `horizon` wildcard."""
    return [
        indicators_file(w.run, p, w.horizon) for p in cba_projects(w, int(w.horizon))
    ]


# Combine indicators for all projects into overview CSV
rule combine_indicators:
    input:
        indicators=input_indicators,
    output:
        indicators=RESULTS + "cba/results/{horizon}/indicators_{horizon}.csv",
    log:
        logs("cba/combine_indicators_{horizon}.log"),
    benchmark:
        benchmarks("performances/cba/combine_indicators_{horizon}")
    script:
        scripts("cba/combine_indicators.py")


# Benchmarking
###############


rule plot_cba_benchmark:
    input:
        indicators=project_indicators,
    output:
        plot_file=RESULTS
        + "cba/validation/{horizon}/project_{cba_project}_{horizon}.png",
    log:
        logs("cba/plot_cba_benchmark_{cba_project}_{horizon}.log"),
    benchmark:
        benchmarks("performances/cba/plot_cba_benchmark_{cba_project}_{horizon}")
    params:
        area=config_provider("cba", "area"),
    script:
        scripts("cba/plot_benchmark_indicators.py")


def benchmark_horizons(w: Wildcards) -> list[int]:
    """Return the CBA planning horizons of the run with reference values to benchmark against."""
    return [h for h in cba_horizons(w) if h in REFERENCE_HORIZONS]


rule make_cba_benchmark:
    input:
        indicators=lambda w: expand(
            rules.combine_indicators.output.indicators,
            run=w.run,
            horizon=benchmark_horizons(w),
        ),
    output:
        kpis=RESULTS + "cba/validation/kpis_all_years.csv",
        project_values=RESULTS + "cba/validation/project_values_all_years.csv",
    log:
        logs("cba/make_cba_benchmark.log"),
    benchmark:
        benchmarks("performances/cba/make_cba_benchmark")
    script:
        scripts("cba/make_cba_benchmark.py")


rule plot_summary_projects_benchmark:
    input:
        project_values=rules.make_cba_benchmark.output.project_values,
        kpis=rules.make_cba_benchmark.output.kpis,
    output:
        plot_file=RESULTS + "cba/validation/{horizon}/summary_benchmark_{horizon}.png",
    log:
        logs("cba/plot_summary_projects_benchmark_{horizon}.log"),
    benchmark:
        benchmarks("performances/cba/plot_summary_projects_benchmark_{horizon}")
    params:
        area=config_provider("cba", "area"),
        bench_colors=config_provider("plotting", "benchmarking", "colors"),
    script:
        scripts("cba/plot_benchmark_indicators.py")


def weather_scenario_indicators(
    w: Wildcards, horizons: list[int], projects: list[str] | None = None
) -> list[str]:
    """Return the indicators of the weather-scenario runs of the parent `run` at `horizons`, for `projects` or all projects of a horizon."""
    files = []
    for horizon in horizons:
        wh = Wildcards(fromdict={"run": w.run, "horizon": horizon})
        files += expand(
            rules.make_indicators.output.indicators,
            run=horizon_runs(wh),
            cba_project=projects or cba_projects(w, horizon),
            horizon=horizon,
        )
    return files


rule summarize_indicators_per_project:
    input:
        indicators=lambda w: weather_scenario_indicators(
            w, project_horizons(w), [w.cba_project]
        ),
        weighted=lambda w: expand(
            rules.weight_indicators.output.indicators,
            run=w.run,
            cba_project=w.cba_project,
            horizon=project_horizons(w),
        ),
    output:
        plot_file=RESULTS
        + "cba/graphs/all/weather_scenarios_{cba_project}_all_horizons.png",
    log:
        logs("cba/summarize_indicators_{cba_project}.log"),
    benchmark:
        benchmarks("performances/cba/summarize_indicators_{cba_project}")
    params:
        area=config_provider("cba", "area"),
    script:
        scripts("cba/summarize_indicators.py")


rule summarize_all_indicators:
    input:
        indicators=lambda w: weather_scenario_indicators(w, cba_horizons(w)),
    output:
        plot_file=RESULTS + "cba/graphs/all/weather_scenarios_all.png",
    log:
        logs("cba/summarize_all_indicators.log"),
    benchmark:
        benchmarks("performances/cba/summarize_all_indicators")
    params:
        area=config_provider("cba", "area"),
    script:
        scripts("cba/summarize_all.py")


def project_horizons(w: Wildcards) -> list[int]:
    """Return the CBA planning horizons of the run at which the `cba_project` wildcard is assessed."""
    return [h for h in cba_horizons(w) if w.cba_project in cba_projects(w, h)]


def run_cba_inputs(w: Wildcards) -> list[str]:
    """Return the CBA targets of a run: per horizon its combined indicators, and with benchmarking the accuracy indicators over all horizons and per reference horizon the summary benchmark, for a parent also the project benchmarks."""
    inputs = []
    benchmarking = config_provider("benchmarking", "enable")(w)
    if benchmarking and benchmark_horizons(w):
        inputs += expand(rules.make_cba_benchmark.output.kpis, run=w.run)
        inputs += expand(
            rules.plot_summary_projects_benchmark.output.plot_file,
            run=w.run,
            horizon=benchmark_horizons(w),
        )
    for horizon in cba_horizons(w):
        inputs += expand(
            rules.combine_indicators.output.indicators, run=w.run, horizon=horizon
        )
        if not benchmarking:
            continue
        if is_parent(w.run):
            inputs += expand(
                rules.plot_cba_benchmark.output.plot_file,
                run=w.run,
                cba_project=cba_projects(w, horizon),
                horizon=horizon,
            )
    return inputs


def weather_scenarios_cba_inputs(w: Wildcards) -> list[str]:
    """Return the CBA targets that show the spread across the weather-scenario runs of a parent."""
    projects = sorted({p for h in cba_horizons(w) for p in cba_projects(w, h)})
    return expand(
        rules.summarize_indicators_per_project.output.plot_file,
        run=w.run,
        cba_project=projects,
    ) + expand(rules.summarize_all_indicators.output.plot_file, run=w.run)


# Collect
##########


rule cba:
    input:
        lambda w: [
            f
            for run in RUNS + WEIGHTED_RUNS
            for f in run_cba_inputs(run_wildcards(run))
        ],
        lambda w: [
            f
            for run in WEIGHTED_RUNS
            for f in weather_scenarios_cba_inputs(run_wildcards(run))
        ],


def presolved_sb_networks(run: str) -> list[str]:
    w = run_wildcards(run)
    if not config_provider("cba", "cba_scenario_input", "use_presolved", default=False)(
        w
    ):
        return []
    version = get_presolved_sb_version(w)
    return [presolved_network(version, horizon) for horizon in cba_horizons(w)]


# collect rules
rule prepare_references:
    input:
        lambda w: expand_runs(
            resources("cba/networks/reference_{horizon}.nc"), horizons=cba_horizons
        ),


rule collect_cba_data:
    input:
        lambda w: [f for run in RUNS for f in presolved_sb_networks(run)],
        lambda w: expand(
            rules.clean_projects.output,
            run=BASE_RUNS,
        ),
