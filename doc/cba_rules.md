<!-- SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp> -->
<!-- SPDX-License-Identifier: CC-BY-4.0 -->

# Cost-Benefit Analysis (CBA)

The Cost-Benefit Analysis (CBA) workflow is implemented in `rules/cba.smk`. Rules are organised into stages: `Retrieve`, `Build MSV`, `Build rolling horizon`, `Postprocess` and `Benchmark`. In addition, a `Collect` stage provides convenient target rules that run the workflow up to a specific stage, aggregating each stage's output across all configured wildcards.

## Retrieve

!!! note

    When `cba.cba_scenario_input.use_presolved` is `true`, the SB rule
    [`retrieve_presolved_networks`](sb_rules.md#rule-retrieve_presolved_networks)
    retrieves the pre-solved SB networks used as CBA inputs.

### Rule `retrieve_tyndp_cba_projects`

Downloads the CBA project explorer dataset, containing project definitions.

## Build MSV

### Rule `clean_projects` *(checkpoint)*

::: clean_projects

### Rule `clean_tyndp_indicators`

::: clean_tyndp_indicators

### Rule `clean_tyndp_cba_market_outputs`

::: clean_tyndp_cba_market_outputs

### Rule `simplify_sb_network`

::: simplify_sb_network

### Rule `build_sb_to_cba_corrections`

::: build_sb_to_cba_corrections

### Rule `fix_reference_sb_to_cba`

::: fix_reference_sb_to_cba

### Rule `prepare_reference`

::: prepare_reference

### Rule `build_msv_snapshot_weightings`

::: build_msv_snapshot_weightings

## Build rolling horizon

### Rule `prepare_rolling_horizon`

::: prepare_rolling_horizon

### Rule `prepare_project`

::: prepare_project

### Rule `prepare_soc_boundary_project`

Adds a storage project to the reference network for its full-year optimisation. Only runs for the projects in `cba: storage: soc_boundary_projects`. Shares the script with [`prepare_project`](#rule-prepare_project).

## Solve

### Rule `solve_cba_msv_extraction`

::: solve_cba_msv_extraction

### Rule `solve_soc_boundary_project`

Solves the reference network with a storage project over the full year. [`prepare_project`](#rule-prepare_project) pins the level of the project store at window boundaries to this solution. Shares the script and settings with [`solve_cba_msv_extraction`](#rule-solve_cba_msv_extraction).

### Rule `solve_cba_reference_network`

Solves the reference network using the rolling horizon approach. Shares the script with
[`solve_cba_network`](#rule-solve_cba_network).

::: solve_cba_network

### Rule `solve_cba_network`

Solves the CBA network using the rolling horizon approach. Shares the script with [`solve_cba_reference_network`](#rule-solve_cba_reference_network).

::: solve_cba_network

## Postprocess

### Rule `make_indicators`

::: make_indicators

### Rule `weight_indicators`

::: weight_indicators

### Rule `combine_indicators`

::: combine_indicators

## Benchmark

### Rule `plot_cba_benchmark`

Plots per-project indicator benchmarking charts comparing computed indicators against
TYNDP 2024 reference values.

::: plot_benchmark_indicators

### Rule `make_cba_benchmark`

::: make_cba_benchmark

### Rule `summarize_indicators_per_project`

::: summarize_indicators

### Rule `summarize_all_indicators`

::: summarize_all

## Collect

Aggregate rules that run the corresponding base rule across all configured wildcards. They do not have dedicated scripts.

### Rule `prepare_references`

Aggregate [`prepare_reference`](#rule-prepare_reference) outputs.

### Rule `collect_cba_data`

Collects the data the CBA needs before the [`clean_projects`](#rule-clean_projects-checkpoint)
checkpoint expands the graph: the project data the checkpoint reads, and the pre-solved SB networks
where `cba: cba_scenario_input: use_presolved: true`. Running the rule also runs the checkpoint.
Used by `pixi run collect-data-cba`, see
[Filling the cache with network access](retrieve.md#local_cache_online).

### Rule `cba`

Top-level target rule. Collects the results of each weather-scenario run (e.g. `NT/2030/ws003`)
and, for each scenario (e.g. `NT`), the results weighted over its weather-scenario runs and the
plots of their spread.
