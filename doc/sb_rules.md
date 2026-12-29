<!-- SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp> -->
<!-- SPDX-License-Identifier: CC-BY-4.0 -->

# Scenario Building (SB)

The Scenario Building (SB) workflow is implemented in `rules/sb.smk`. Rules are organised into stages: `Retrieve`, `Development`, `Build electricity`, `Build sector`, `Postprocess`, `Benchmark` and `Explore`. In addition, a `Collect` stage provides convenient target rules that run the workflow up to a specific stage, aggregating each stage's output across all configured wildcards.

## Retrieve

### Rule `retrieve_tyndp_2026`

Downloads the TYNDP 2026 data package, see [TYNDP 2026 data](tyndp_2026.md).

### Rule `retrieve_tyndp_pecd`

Downloads the PECD dataset.

### Rule `retrieve_presolved_networks`

Downloads pre-solved networks from a previous Open-TYNDP release (*preliminary outcomes*
published on [Zenodo](https://doi.org/10.5281/zenodo.18608105)) and extracts the solved network
for each planning horizon. These can be investigated with PyPSA-Explorer's web interface
using the [`launch_presolved_explorer`](#rule-launch_presolved_explorer) rule without having to re-run the workflow.
The CBA workflow uses the same networks when `cba.cba_scenario_input.use_presolved` is `true`.

**Relevant Settings**

```yaml
data:
    open_tyndp_prelim:
        source:
        version:

cba:
    cba_scenario_input:
        use_presolved:
        sb_version:
```

**Outputs**

- `data/open_tyndp_prelim/{source}/{version}/solved_{horizon}.nc` (releases from v0.10)
- `data/open_tyndp_prelim/{source}/{version}/base_s_all___{horizon}.nc` (releases before v0.10)

## Development

### Rule `prepare_tyndp_pecd_release`

::: prepare_tyndp_pecd_release

## Build electricity

### Rule `build_tyndp_demand`

::: build_tyndp_demand

### Rule `clean_tyndp_pecd_data`

::: clean_tyndp_pecd_data

### Rule `build_renewable_profiles_pecd`

::: build_renewable_profiles_pecd

### Rule `build_tyndp_pemmdb_data`

::: build_tyndp_pemmdb_data

### Rule `build_tyndp_nuclear_profiles`

::: build_tyndp_nuclear_profiles

### Rule `clean_tyndp_hydro_inflows`

::: clean_tyndp_hydro_inflows

### Rule `clean_tyndp_hydro_constraints`

::: clean_tyndp_hydro_constraints

### Rule `build_tyndp_hydro_profile`

::: build_tyndp_hydro_profile

### Rule `build_electricity_demand_base_tyndp`

Extends the upstream [`build_electricity_demand_base`](preparation.md#rule-build_electricity_demand_base) rule with TYNDP-specific load data. Builds
the electricity demand for the simplified network from the TYNDP electricity market demand prepared by
[`build_tyndp_demand`](#rule-build_tyndp_demand), once per planning horizon.

### Rule `cluster_electricity_demand_tyndp`

Extends the upstream `cluster_electricity_demand` rule to aggregate the
per-horizon TYNDP electricity market demand onto the clustered network buses, so that
[`compose_network`](preparation.md#compose) can attach it directly.

## Build sector

### Rule `build_tyndp_gas_demand`

::: build_tyndp_gas_demand

### Rule `build_tyndp_cop_profiles`

::: build_tyndp_cop_profiles

### Rule `build_tyndp_hybrid_heating`

::: build_tyndp_hybrid_heating

### Rule `build_tyndp_wheeling_charges`

::: build_tyndp_wheeling_charges

### Rule `build_tyndp_ev_fleets`

::: build_tyndp_ev_fleets

### Rule `build_tyndp_h2_network`

::: build_tyndp_h2_network

### Rule `build_tyndp_h2_imports`

::: build_tyndp_h2_imports

### Rule `clean_tyndp_smr`

::: clean_tyndp_smr

### Rule `clean_tyndp_h2_storages`

::: clean_tyndp_h2_storages

### Rule `build_tyndp_synfuels`

::: build_tyndp_synfuels

### Rule `group_tyndp_conventionals`

::: group_tyndp_conventionals

### Rule `build_tyndp_p2g_shares`

::: build_tyndp_p2g_shares

## Postprocess

### Rule `plot_base_hydrogen_network`

::: plot_base_hydrogen_network

## Benchmark

### Rule `clean_tyndp_dashboard_benchmark`

::: clean_tyndp_dashboard_benchmark

### Rule `clean_tyndp_report_benchmark`

::: clean_tyndp_report_benchmark

### Rule `build_statistics`

::: build_statistics

### Rule `weight_benchmark`

::: weight_benchmark

### Rule `make_benchmark`

::: make_benchmark

### Rule `plot_benchmark`

::: plot_benchmark

### Rule `plot_price_duration_curves`

::: plot_price_duration_curves

## Collect

Aggregate rules that run the corresponding base rule across all configured wildcards. They do not have dedicated scripts.

### Rule `clean_pecd_datas`

Aggregate [`clean_tyndp_pecd_data`](#rule-clean_tyndp_pecd_data) outputs.

### Rule `build_renewable_profiles_pecds`

Aggregate [`build_renewable_profiles_pecd`](#rule-build_renewable_profiles_pecd) outputs.

### Rule `prepare_benchmarks`

Aggregate benchmark inputs before the benchmarking stage.

### Rule `make_benchmarks`

Aggregate [`make_benchmark`](#rule-make_benchmark) outputs.

### Rule `plot_benchmarks`

Aggregate [`plot_benchmark`](#rule-plot_benchmark) and [`plot_price_duration_curves`](#rule-plot_price_duration_curves) outputs.

### Rule `build_tyndp_pemmdb_datas`

Aggregate [`build_tyndp_pemmdb_data`](#rule-build_tyndp_pemmdb_data) outputs.

### Rule `build_tyndp_gas_demands`

Aggregate [`build_tyndp_gas_demand`](#rule-build_tyndp_gas_demand) outputs.

## Explore

### Rule `launch_explorer`

::: launch_explorer

### Rule `launch_presolved_explorer`

Mirrors the [`launch_explorer`](#rule-launch_explorer) rule to launch the PyPSA-Explorer web interface with
pre-solved SB networks from previous Open-TYNDP release runs (see [`retrieve_presolved_networks`](#rule-retrieve_presolved_networks)).

### Rule `close_explorers`

Closes all open local instances of launched PyPSA-Explorers and frees up used ports again.
