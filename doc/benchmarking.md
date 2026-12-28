<!-- SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp> -->
<!-- SPDX-License-Identifier: CC-BY-4.0 -->

# Benchmarking

Open-TYNDP includes a structured benchmarking framework that runs automatically with every
workflow execution. It provides systematic, reproducible comparisons of Open-TYNDP model
outcomes against official TYNDP reference data for both the Scenario Building (SB)
and Cost-Benefit Analysis (CBA) phases.

* **Scenario Building** outcomes are compared against the market model outputs from the TYNDP 2026 Time Series Dashboards and the TYNDP 2026 Scenario Report data figures.
* **Cost-Benefit Analysis** indicators are benchmarked for all calculated indicators and
  all projects against the official [TYNDP 2024 CBA results](https://tyndp2024.entsoe.eu/projects-map/transmission).

Benchmarking results continue to be published with every release on [Zenodo](https://doi.org/10.5281/zenodo.18608105).  View the [project website](https://open-tyndp.openenergytransition.org) for a detailed explanation of the results.

!!! warning
    Open-TYNDP is under active development and is not yet feature-complete. Scenario Building is benchmarked against TYNDP 2026 and the Cost-Benefit Analysis against TYNDP 2024 (see [outcomes](https://open-tyndp.openenergytransition.org)). The update of the Cost-Benefit Analysis to TYNDP 2026 is in progress. The current [development status](index.md#development-status) and the general [Limitations](limitations.md) are important to understand before using the model.

## Benchmarking Methodology

The benchmarking is based on the methodology proposed by [Wen et al. (2022)](https://www.sciencedirect.com/science/article/pii/S0306261922011667). This methodology
provides a multi-criteria approach to ensure:

- the **diversity** (each indicator has its own added value),
- the **effectiveness** (each indicator provides essential and correct information),
- the **robustness** (against diverse units and orders of magnitude), and
- the **compatibility** (can be used to compare across countries) of the selected set of
  indicators.

This methodology defines the following accuracy indicators:

- **Missing**: Count of carriers / sectors dropped due to missing values.
- **sMPE** (Symmetric Mean Percentage Error): Indicates the direction of the deviation,
  showing if outputs are overall overestimated or underestimated.
- **sMAPE** (Symmetric Mean Absolute Percentage Error): Indicates the absolute magnitude
  of the deviations, avoiding the cancellation of negative and positive errors.
- **sMdAPE** (Symmetric Median Absolute Percentage Error): Provides skewness information
  to complement sMAPE.
- **RMSLE** (Root Mean Square Logarithmic Error): Complements the percentage errors by
  showing logarithmic deviation values.
- **Growth error**: Shows the error on the temporal scale. This indicator is not applied
  to dynamic time series (i.e. hourly generation profiles).

## Scenario Building Benchmarking

### Metrics

Scenario Building outcomes are compared against two TYNDP 2026 reference sources, both only available
for the NT+ scenario:

* **Time Series Dashboards** (preferred reference): market model outputs at node level, read for the
  weather scenario of each weather-scenario run (see `representative_weather_scenarios_tyndp`). For a scenario, the
  Open-TYNDP statistics and the Dashboard outputs of its runs are weighted per planning horizon
  with the weights of the representative weather scenarios, renormalized over the selected ones, and
  benchmarked as well.
  Besides the tables shared with the Scenario Report, the `electricity_prosumer_demand` table
  compares the prosumer demand and the `ev_charging` table compares the grid side EV charging
  (`BEV charger`) and V2G discharging (`V2G`) per node. V2G is also compared to the Scenario Report
  (figure 61).
* **Scenario Report Data Figures**: EU27 metrics complementing the Dashboards:

    * Exogenous inputs:

        * Final energy demand per carrier, EU27 (TWh), (Fig 4)
        * Total electricity consumption, EU27 (TWh), (Fig 35)
        * Total methane consumption, EU27 (TWh), (Fig 46)
        * Total hydrogen consumption, EU27 (TWh), (Fig 41)

    * Investment and dispatch modelling outputs:

        * Installed electricity generation and storage capacity, EU27 (GW), (Fig 57)
        * Electricity generation by technology, EU27 (TWh), (Fig 58)
        * Methane supply, EU27 (TWh), (Fig 70)
        * Hydrogen supply, EU27 (TWh), (Fig 74)
        * E-fuel supply, EU27 (TWh), (Fig 79)
        * Biomass supply and utilisation, EU27 (TWh), (Fig 81)
        * Energy imports, EU27 (TWh), (Fig 83)

Benchmarks are computed per table only for planning horizons available in both Open-TYNDP and the reference data.

Hourly time series from the TYNDP reference data are aggregated to match the temporal resolution of
Open-TYNDP. Summary tables are computed for both overall and per-carrier results. Spatially
resolved benchmarking at bus and country level is available via the
`benchmarking.spatial.by_bus` and `benchmarking.spatial.by_country` configuration keys.

### Workflow

The SB benchmarking workflow is controlled by `config/benchmarking.default.yaml`.

1. `retrieve_tyndp_2026`: Retrieve the TYNDP 2026 Scenarios Report Data Figures and the TYNDP 2026
   Time Series Dashboards.
2. `clean_tyndp_report_benchmark`: Read and process the raw Scenarios Report data into
   a long-format table.
3. `clean_tyndp_dashboard_benchmark`: Read and process the market model outputs from the Time Series
   Dashboards, including cross-border flows, prices, and country and EU27 level values.
4. `build_statistics`: Compute benchmarking statistics from the optimised network for
   every planning horizon. Each price table `{table}` comes with a table `{table}_load` holding
   the load per bus (and its Pan-EU sum) that weights the Pan-EU price; the Dashboard outputs
   provide the same tables.
5. `weight_benchmark`: Weight the statistics and the Dashboard outputs of the weather-scenario
   runs of a scenario per planning horizon. All rows are annual quantities (energies,
   capacities, flows, time-averaged prices and hours), so the weighted sum is their expected value.
   A gap propagates: a row with an undefined value (e.g. the price of a bus without energy balance)
   in, or missing from, any run is undefined in the weighted results. Each price table `{table}` is
   replaced by two variants: `{table}_probability_weighted` averages the prices across the runs with the
   weights of the representative weather scenarios, `{table}_load_weighted` with these weights times the load of
   the bus in each run (`{table}_load`).
6. `make_benchmark`: Compute accuracy indicators comparing model outcomes against the
   market model outputs from the Time Series Dashboards and the Scenarios Report, per
   weather-scenario run and for the weighted results of each scenario. The weighted results
   benchmark the `_probability_weighted` prices, the expected value of the time-averaged price of a run.
7. `make_benchmarks`: Collect outputs from all `make_benchmark` runs.
8. `plot_benchmark`: Generate visualisation outputs.
9. `plot_price_duration_curves`: Plot the EU27 load-weighted hourly price duration curves of
   electricity and hydrogen of each scenario.
10. `plot_benchmarks`: Collect outputs from all `plot_benchmark` and `plot_price_duration_curves` runs.

The benchmarking outputs of each weather-scenario run and the weighted ones of each scenario are
stored in separate directories:

```
results/NT/2030/ws003/benchmarks/tyndp-2026/            per weather-scenario run
results/NT/benchmarks/tyndp-2026/                       weighted per scenario
results/NT/benchmarks/tyndp-2026/resources/weighted/    weighted statistics and Dashboard outputs
```

Each of these directories contains:

* `resources/` — processed benchmarking inputs from Open-TYNDP, the TYNDP 2026 Scenarios Report and the TYNDP 2026 Time Series Dashboards.
* `csvs_all_years/` — quantitative tables.
* `graphics_all_years/by_bus/` and `graphics_all_years/by_country/` — figures at bus and country level.
* `graphics_all_years/price_duration_curves/` — EU27 load-weighted hourly price duration curves of electricity and hydrogen (scenario directory only).
* `kpis_all_years_by_bus.csv` — summary table aggregated from bus level KPIs.
* `kpis_all_years_by_country.csv` — summary table aggregated from country level KPIs.
* `kpis_all_years_by_bus.pdf` — summary figure aggregated from bus level KPIs.
* `kpis_all_years_by_country.pdf` — summary figure aggregated from country level KPIs.

The structure of these outputs can be validated in the published preliminary benchmarking results on [Zenodo](https://doi.org/10.5281/zenodo.18608105).

<!-- TODO: Update the figure to the current workflow, including `weight_benchmark` and `plot_price_duration_curves`. -->

![](img/tyndp/benchmarking_workflow.png)

### Price duration curves

The figures in `graphics_all_years/price_duration_curves/` compare the hourly EU27 prices of Open-TYNDP with those of
the Time Series Dashboards. Both sides cover the EU27 market zones and include load shedding:

| | Open-TYNDP | Time Series Dashboards |
|---|---|---|
| Electricity zones | `AC` buses of category `onshore` | Sheet `E-Market` |
| Hydrogen zones | `H2` buses of category `Z2` | Sheet `H2 Zone 2` |
| Price | Marginal price of the bus | `Marginal Cost` |
| Weight | Load on the bus | `Native Demand` |

Each figure shows electricity and hydrogen for one scenario:

| File | Panels |
|---|---|
| `price_duration_curves_EU27_{horizon}.pdf` | Weather scenarios of the planning horizon |
| `price_duration_curves_EU27_cluster{n}.pdf` | Planning horizons, each with its weather scenario of cluster `n` |
| `price_duration_curves_EU27_weighted.pdf` | Planning horizons, each with the pooled hours of its weather scenarios |

The cluster is the position of a weather scenario in `representative_weather_scenarios_tyndp: weights`, starting at 0. In the
weighted figure, each hour counts with the weight of its representative weather scenario, so that the curve of
a planning horizon still covers one year.

Consider the following when reading the figures:

* The mean of a curve differs from the Pan-EU average in the price figures. It is the time average of the hourly
  EU27 prices, whereas the price tables average the time-averaged prices of the Pan-EU zones.
* Some hydrogen zones have a demand but no price in the Dashboards (`EEh2` in 2030, `FIh2N` and `FIh2S` until
  2040). They only count on the Open-TYNDP side, with a small effect on the mean.
* The Dashboards report the exchanges with non-ENTSO-E countries as `Fixed Demand`. Neither side includes them
  in the weights, and Open-TYNDP does not model them
  ([#213](https://github.com/open-energy-transition/open-tyndp/issues/213)).

### Outputs

The examples below are from v0.10, benchmarked against TYNDP 2026.

Example of indicators extracted from `power_generation_ws2009_all_years.csv` by countries
for the NT scenario with hourly resolution:

| Carrier | sMPE | sMAPE | sMdAPE | RMSLE | Growth Error | Missing countries | reference | version |
|---|---|---|---|---|---|---|---|---|
| **Coal + other fossil (incl. biofuels)** | -0.06 | 1.24 | 1.45 | 10.29 | 0.29 | 0 | TYNDP 2026 Dashboard Outputs | v0.10 |
| **Demand shedding** | 1.89 | 1.97 | 2 | 11.06 | -0.01 | 0 | TYNDP 2026 Dashboard Outputs | v0.10 |
| **DSR** | 1.13 | 1.45 | 1.84 | 9.31 | -0.04 | 0 | TYNDP 2026 Dashboard Outputs | v0.10 |
| **Dumped energy** | 0.46 | 0.69 | 0.38 | 6.96 | -0.02 | 0 | TYNDP 2026 Dashboard Outputs | v0.10 |
| **Hydro and pumped storage** | -0.11 | 0.13 | 0.02 | 0.38 | -0.01 | 0 | TYNDP 2026 Dashboard Outputs | v0.10 |
| **Hydrogen** | -0.32 | 0.94 | 0.68 | 7.86 | 0.24 | 0 | TYNDP 2026 Dashboard Outputs | v0.10 |
| **Methane (incl. biofuels)** | -0.16 | 0.66 | 0.44 | 3.77 | 0.03 | 0 | TYNDP 2026 Dashboard Outputs | v0.10 |
| **Nuclear** | 0.06 | 0.07 | 0.04 | 0.1 | -0.01 | 0 | TYNDP 2026 Dashboard Outputs | v0.10 |
| **Oil (incl. biofuels)** | 1.01 | 1.75 | 2 | 11.98 | -1.31 | 0 | TYNDP 2026 Dashboard Outputs | v0.10 |
| **Other non-res** | -0.5 | 0.65 | 0.28 | 4.22 | 0.01 | 0 | TYNDP 2026 Dashboard Outputs | v0.10 |
| **Other res** | -1.04 | 1.05 | 1.17 | 6.58 | 0.02 | 0 | TYNDP 2026 Dashboard Outputs | v0.10 |
| **Solar** | 0.02 | 0.03 | 0 | 0.09 | 0 | 0 | TYNDP 2026 Dashboard Outputs | v0.10 |
| **SRES electricity** | 0.23 | 0.89 | 0.65 | 7.21 | -0.74 | 0 | TYNDP 2026 Dashboard Outputs | v0.10 |
| **Wind offshore** | 0.01 | 0.05 | 0.02 | 0.11 | 0 | 0 | TYNDP 2026 Dashboard Outputs | v0.10 |
| **Wind onshore** | -0.04 | 0.06 | 0.01 | 0.22 | 0 | 0 | TYNDP 2026 Dashboard Outputs | v0.10 |
| **Solar thermal** | — | — | — | — | — | 0 | TYNDP 2026 Dashboard Outputs | v0.10 |

Example of figure created for the final energy demand for the NT scenario in 2030 with
hourly resolution:

![](img/tyndp/benchmarking_fed_NT_2030.png)

Example of figure created for the power capacity for
the NT scenario in 2030 with hourly resolution:

![](img/tyndp/benchmarking_power_capacity_NT_2030.png)

Example of figure created for the cross-border flows between countries (focusing on incorrect net direction) for the NT scenario in 2030 with
hourly resolution:

![](img/tyndp/benchmarking_elec_crossborder_NT_2030.png)

Example of figure created for the electricity prices by country for the NT scenario in 2030 with
hourly resolution:

![](img/tyndp/benchmarking_elec_price_NT_2030.png)

Example of summary indicators extracted from `kpis_all_years_by_country.csv` for the NT
scenario with hourly resolution:

| Metric | sMPE | sMAPE | sMdAPE | RMSLE | Growth Error | Missing carriers | Missing countries | reference | version |
|---|---|---|---|---|---|---|---|---|---|
| biomass_supply | -0.06 | 0.1 | 0 | 0.4 | 0.01 | 2 | 0 | TYNDP 2026 Scenarios Report | v0.10 |
| crossborder_electricity | -0.1 | 0.51 | 0.17 | 0.74 | -0.01 | 0 | 1 | TYNDP 2026 Dashboard Outputs | v0.10 |
| crossborder_hydrogen | 0.08 | 0.31 | 0.09 | 1.47 | 0 | 0 | 2 | TYNDP 2026 Dashboard Outputs | v0.10 |
| electricity_demand | 0.01 | 0.06 | 0 | 0.16 | 0 | 0 | 3 | TYNDP 2026 Dashboard Outputs | v0.10 |
| electricity_price | -0.05 | 0.18 | 0.13 | 0.3 | 0 | 0 | 0 | TYNDP 2026 Dashboard Outputs | v0.10 |
| electricity_prosumer_demand | 0 | 0 | 0 | 0 | 0 | 0 | 0 | TYNDP 2026 Dashboard Outputs | v0.10 |
| energy_imports | 0 | 0.19 | 0.18 | 0.22 | -0.02 | 0 | 0 | TYNDP 2026 Scenarios Report | v0.10 |
| ev_charging | -0.13 | 0.15 | 0.03 | 0.33 | 0 | 0 | 0 | TYNDP 2026 Dashboard Outputs | v0.10 |
| final_energy_demand | -0.05 | 0.11 | 0.05 | 0.18 | 0 | 0 | 0 | TYNDP 2026 Scenarios Report | v0.10 |
| hybrid_heating | -0.31 | 0.51 | 0.11 | 3.95 | 0 | 0 | 0 | TYNDP 2026 Dashboard Outputs | v0.10 |
| hydrogen_demand | -0.12 | 0.3 | 0 | 3.49 | 0 | 0 | 0 | TYNDP 2026 Dashboard Outputs | v0.10 |
| hydrogen_price | 0.14 | 0.27 | 0.18 | 0.44 | 0.03 | 0 | 3 | TYNDP 2026 Dashboard Outputs | v0.10 |
| hydrogen_supply | 0.73 | 0.84 | 0.18 | 8.19 | 0.01 | 1 | 0 | TYNDP 2026 Dashboard Outputs | v0.10 |
| methane_demand | -0.23 | 0.7 | 0.21 | 5.15 | 0 | 1 | 1 | TYNDP 2026 Scenarios Report | v0.10 |
| methane_supply | -0.09 | 0.37 | 0.17 | 1.33 | -0.01 | 2 | 0 | TYNDP 2026 Scenarios Report | v0.10 |
| power_capacity | 0 | 0 | 0 | 0.02 | 0 | 1 | 4 | TYNDP 2026 Dashboard Outputs | v0.10 |
| power_generation | 0.19 | 0.7 | 0.2 | 6.26 | 0 | 1 | 0 | TYNDP 2026 Dashboard Outputs | v0.10 |
| synfuel_supply | -0.17 | 0.26 | 0.02 | 1.29 | 0 | 0 | 0 | TYNDP 2026 Dashboard Outputs | v0.10 |
| Total (excl. time series) | -0.09 | 0.21 | 0 | 1.96 | 0 | 11 | — | — | v0.10 |

Example of summary figure created for the NT scenario with hourly resolution:

![](img/tyndp/benchmarking_overview_NT.png)

### Naming conventions

To align naming conventions across data sources, Open-TYNDP uses a mapping table defined in [tyndp_technology_map.csv](https://github.com/open-energy-transition/open-tyndp/blob/master/data/tyndp_technology_map.csv). This table maps the different naming conventions between the Open-TYNDP, various input data sources and benchmarking tables. It contains the following columns:

* **pemmdb_carrier**: Higher level carrier names as listed in the PEMMDB v2.4 dataset.
* **pemmdb_type**: Specific carrier technology type as listed in the PEMMDB v2.4 dataset.
* **pecd_hydro_inflows**: Hydro technology codes as listed in the PECD v4.2 hydro inflows dataset.
* **pecd_carrier**: Carrier names as listed in the PECD v4.2 dataset.
* **tyndp_dashboard_carrier**: Carrier names as listed in the TYNDP 2026 Time Series Dashboards.
* **tyndp_report_carrier**: Carrier names as listed in the TYNDP 2026 Scenarios Report.
* **open_tyndp_carrier**: Open-TYNDP carrier naming convention representing either an energy carrier or a technology, depending on the context.
* **open_tyndp_index**: Open-TYNDP technology naming convention found in the component index.
* **open_tyndp_nice_name**: Open-TYNDP nice names for better readability and aggregation of technologies for reporting purposes.
* **benchmarking_capacity**: Naming convention for the benchmarking framework's `power_capacity` table.
* **benchmarking_generation**: Naming convention for the benchmarking framework's `power_generation` table.
* **benchmarking_fed**: Naming convention for the benchmarking framework's `final_energy_demand` table.
* **benchmarking_elec_demand**: Naming convention for the benchmarking framework's `electricity_demand`, `electricity_prosumer_demand` and `ev_charging` tables.
* **benchmarking_ch4_demand**: Naming convention for the benchmarking framework's `methane_demand` table.
* **benchmarking_h2_demand**: Naming convention for the benchmarking framework's `hydrogen_demand` table.
* **benchmarking_ch4_supply**: Naming convention for the benchmarking framework's `methane_supply` table.
* **benchmarking_h2_supply**: Naming convention for the benchmarking framework's `hydrogen_supply` table.
* **benchmarking_biomass_supply**: Naming convention for the benchmarking framework's `biomass_supply` table.
* **benchmarking_energy_imports**: Naming convention for the benchmarking framework's `energy_imports` table.
* **benchmarking_synfuel_supply**: Naming convention for the benchmarking framework's `synfuel_supply` table. Dashboard values are mapped by element (e.g. `sng Imports`) instead of category.
* **benchmarking_prices**: Naming convention for the benchmarking framework's different `price` tables.
* **benchmarking_shed_hours**: Naming convention for the benchmarking framework's `electricity_demand_shedding_hours` and `hydrogen_demand_shedding_hours` tables.
* **open_tyndp_type**: Open-TYNDP technology type for grouping together detailed technologies if `electricity:group_tyndp_conventionals` is enabled in the configuration.
* **pypsa_eur_carrier**: Corresponding PyPSA-Eur carrier/technology if applicable.
* **comment**: Any additional comments.

The complete technology mapping is shown below. Scroll horizontally and vertically to explore the table.

<div class="scrollable-table" markdown="1">

{{ read_csv("data/tyndp_technology_map.csv", keep_default_na=False) }}

</div>

## Cost-Benefit Analysis Benchmarking

CBA indicators computed by Open-TYNDP are benchmarked against the official [TYNDP 2024 CBA results](https://tyndp2024.entsoe.eu/projects-map/transmission) for all calculated
indicators (B1-B4) and all transmission projects. The comparison covers both individual climate year
runs and multi-climate year averages.

### Metrics

The following CBA indicators are benchmarked:

* **B1: Social Economic Welfare (SEW):** Quantifies the change in operational system costs (socio-economic welfare).
* **B2: Social costs of CO2 emissions:** Calculates the impact using societal cost assumptions (low, central, high).
* **B3: RES integration costs:** Tracks changes in renewable capacity, generation, and avoided curtailment.
* **B4: Non-direct greenhouse emissions:** Quantifies pollutants (NOx, SO2, PM, etc.) using fuel consumption multipliers.

### Accuracy Indicators

The rule `make_cba_benchmark` summarizes the benchmark in `cba/validation/kpis_all_years.csv`,
with one row per planning horizon, project type (transmission, storage) and CBA indicator. The planning
horizons are 2030 and 2040, the only ones with TYNDP 2024 reference values, and `all` for both together.
Each row covers all projects of its planning horizons. The columns are:

* **sMPE**, **sMAPE**, **sMdAPE**: accuracy indicators defined in the
  [methodology](#benchmarking-methodology). RMSLE and growth error are left out as they require
  positive values, while CBA indicators can be negative.
* **Pairs**: number of compared values, one per project and planning horizon.
* **Missing projects**: number of projects without a value in one of the sources for at least one
  of the planning horizons. These values are not compared.
* **reference**, **version**: reference data source and Open-TYNDP version that computed the accuracy indicators.

Only indicators available in both sources for a project type are included. The mean of the TYNDP 2024
values is used, or the central value for the societal cost of CO2 emissions, or the single reported
value where TYNDP 2024 gives no statistics, as for the RES capacity change.

The compared values are written to `cba/validation/project_values_all_years.csv`, one row per project type,
CBA indicator, project and planning horizon. The summary plot of each planning horizon,
`cba/validation/{horizon}/summary_benchmark_{horizon}.png`, shows these values by project type,
with the accuracy indicators of `kpis_all_years.csv`. It is only drawn for 2030 and 2040.

### Per Climate Year

Indicators are first benchmarked for each individual climate year run (e.g. WS2009, WS2008,
WS1995). This allows deviations to be traced to specific weather conditions and isolates
the effect of inter-annual climate variability on project benefits. For each climate year,
all four indicators (B1–B4) are compared against the TYNDP 2024 reference values for every
transmission project.

### Averaged Indicators

Following the TYNDP 2024 methodology, indicators are also compared after averaging across
the three climate years. A weighted average is calculated using weights for each climate year provided by the [TYNDP 2024 CBA Implementation Guidelines](https://tyndp.entsoe.eu/resources/tyndp-2024-methodology-cba-implementation-guidelines-for-consultation-1n): 0.233 for 1995, 0.367 for 2008 and 0.4 for 2009.

This averaged comparison is the primary benchmarking target, as it
reflects the same aggregation approach used in the official TYNDP 2024 CBA. Deviations in
the averaged indicators provide the most direct measure of how closely Open-TYNDP reproduces
the official CBA outcomes at the project level.

### Workflow

The CBA benchmarking workflow runs automatically after the CBA solve steps and produces
per-indicator, per-project comparison figures and summary tables for both the individual
climate year and averaged results. Output files follow the same structure as the SB
benchmarking and are stored under `results/[run]/cba/`.
