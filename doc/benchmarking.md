<!-- SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp> -->
<!-- SPDX-License-Identifier: CC-BY-4.0 -->

# Benchmarking

Open-TYNDP includes a structured benchmarking framework that runs automatically with every
workflow execution. It provides systematic, reproducible comparisons of Open-TYNDP model
outcomes against official TYNDP 2024 reference data for both the Scenario Building (SB)
and Cost-Benefit Analysis (CBA) phases.

* **Scenario Building** outcomes are compared against the [TYNDP 2024 Market Model Output Files](https://2024.entsos-tyndp-scenarios.eu/download/) and the [TYNDP 2024 Final Scenario Report](https://2024.entsos-tyndp-scenarios.eu/wp-content/uploads/2025/01/TYNDP_2024_Scenarios_Report_FInal_Version_250128_web.pdf).
* **Cost-Benefit Analysis** indicators are benchmarked for all calculated indicators and
  all projects against the official [TYNDP 2024 CBA results](https://tyndp2024.entsoe.eu/projects-map/transmission).

Benchmarking results continue to be published with every release on [Zenodo](https://doi.org/10.5281/zenodo.18608105) (currently only Scenario Building results).  View the [project website](https://open-tyndp.openenergytransition.org) for a detailed explanation of the results.

!!! warning
    Open-TYNDP is under active development and is not yet feature-complete. As of v0.7, Open-TYNDP was successfully benchmarked against TYNDP 2024 (see [outcomes](https://open-tyndp.openenergytransition.org)). The current [development status](index.md#development-status) and the general [Limitations](limitations.md) are important to understand before using the model.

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

The following metrics from the [TYNDP 2024 Scenarios Report](https://2024.entsos-tyndp-scenarios.eu/wp-content/uploads/2025/01/TYNDP_2024_Scenarios_Report_FInal_Version_250128_web.pdf)
are considered relevant for Scenario Building benchmarking:

* Exogenous inputs:

  * Final energy demand by fuel, EU27 (TWh), (Fig 5, p24 and Fig 51, p63)
  * Electricity demand per sector, EU27 (TWh), (Fig 6, p25 and Fig 52, p63)
  * Methane demand by sector, EU27 (TWh), (Fig 8, p27 and Fig 53, p64)
  * Hydrogen demand by sector, EU27 (TWh), (Fig 10, p28 and Fig 54, p64)

* Investment and dispatch modelling outputs:

  * Net installed capacity for electricity generation, EU27 (GW), (Fig 25, p39 and Fig 55, p65)
  * Electricity generation, EU27 (TWh), (Fig 26, p39 and Fig 56, p65)
  * Methane supply, EU27 (TWh), (Fig 32, p45 and Fig 57, p66)
  * Hydrogen supply, EU27 (TWh), (Fig 33, p46 and Fig 58, p67)
  * Biomass supply, EU27 (TWh), (Fig 59, p67)
  * Energy imports, EU27 (TWh), (Fig 40, p51 and Fig 60, p68)
  * Hourly generation profile of power generation, (Fig 30, p35)

The data is published in the [Scenarios package](https://2024-data.entsos-tyndp-scenarios.eu/files/reports/TYNDP-2024-Scenarios-Package-20250128.zip).
In addition to the Scenarios Report data, data from the [Market Model Outputs](https://2024.entsos-tyndp-scenarios.eu/download/) and the [Visualisation Platform](https://2024.entsos-tyndp-scenarios.eu/visualisation-platform/) are also processed and
included in the relevant figures.

Hourly time series from TYNDP 2024 are aggregated to match the temporal resolution of
Open-TYNDP. Summary tables are computed for both overall and per-carrier results. Spatially
resolved benchmarking at bus and country level is available via the
`benchmarking.spatial.by_bus` and `benchmarking.spatial.by_country` configuration keys.

### Workflow

The SB benchmarking workflow is controlled by `config/benchmarking.default.yaml`.

1. `retrieve_tyndp`: Retrieve the TYNDP 2024 Scenarios Report Data Figures package.
2. `clean_tyndp_report_benchmark`: Read and process the raw Scenarios Report data into
   a long-format table.
3. `clean_tyndp_vp_data`: Read and process the Visualisation Platform data into a
   long-format table.
4. `clean_tyndp_output_benchmark`: Read and process the Market Model Outputs, including
   cross-border flows, prices, and country and EU27 level values.
5. `build_statistics`: Compute benchmarking statistics from the optimised network for
   every planning horizon.
6. `make_benchmark`: Compute accuracy indicators comparing model outcomes against the
   Market Model Outputs, Scenarios Report, and Visualisation Platform.
7. `make_benchmarks`: Collect outputs from all `make_benchmark` runs.
8. `plot_benchmark`: Generate visualisation outputs.
9. `plot_price_duration_curves`: Plot the EU27 load-weighted hourly price duration curves of
   electricity and hydrogen of each scenario.
10. `plot_benchmarks`: Collect outputs from all `plot_benchmark` and `plot_price_duration_curves` runs.

The full set of benchmarking output files is stored under `results/benchmarks/tyndp-2024/`:

* `resources/` — processed benchmarking inputs from both Open-TYNDP and TYNDP 2024.
* `csvs_s_{clusters}_{opts}_{sector_opts}_all_years/` — quantitative tables.
* `graphics_s_{clusters}_{opts}_{sector_opts}_all_years/by_bus/` and `graphics_s_{clusters}_{opts}_{sector_opts}_all_years/by_country/` — figures at bus and country level.
* `graphics_s_{clusters}_{opts}_{sector_opts}_all_years/price_duration_curves_EU27{,_excl_shed,_excl_shed_full}.pdf` — EU27 load-weighted hourly price duration curves of electricity and hydrogen, including and excluding load shedding.
* `kpis_s_{clusters}_{opts}_{sector_opts}_all_years_by_bus.csv` — summary table aggregated from bus level KPIs.
* `kpis_s_{clusters}_{opts}_{sector_opts}_all_years_by_country.csv` — summary table aggregated from country level KPIs.
* `kpis_s_{clusters}_{opts}_{sector_opts}_all_years_by_bus.pdf` — summary figure aggregated from bus level KPIs.
* `kpis_s_{clusters}_{opts}_{sector_opts}_all_years_by_country.pdf` — summary figure aggregated from country level KPIs.

The structure of these outputs can be validated in the published preliminary benchmarking results on [Zenodo](https://doi.org/10.5281/zenodo.18608105).

<!-- TODO: Update the figure to the current workflow, including `plot_price_duration_curves`. -->

![](img/tyndp/benchmarking_workflow.png)

### Price duration curves

The figures in `graphics_s_{clusters}_{opts}_{sector_opts}_all_years/` compare the hourly EU27 prices of Open-TYNDP with those
of the Market Model Outputs:

| Figure | Load shedding | Y-axis |
|---|---|---|
| `price_duration_curves_EU27.pdf` | Included | Clipped |
| `price_duration_curves_EU27_excl_shed.pdf` | Excluded | Clipped |
| `price_duration_curves_EU27_excl_shed_full.pdf` | Excluded | Full price range |

Both sides cover the EU27 market zones:

| | Open-TYNDP | Market Model Outputs |
|---|---|---|
| Electricity zones | `AC` buses | Sheet `Hourly Market Data` |
| Hydrogen zones | `H2` buses, except Zone 1 | Sheet `Hourly H2 Data` |
| Price | Marginal price of the bus | `Marginal Cost` |
| Weight | Load on the bus and on its `low voltage` bus | `Demand` |
| Load shedding price | `load_shedding` costs in the configuration, lowered by the coupling of electricity and hydrogen if `exclude_coupling_effects` is set for the tables `electricity_price_excl_shed` and `hydrogen_price_excl_shed` | `load_shedding` costs in the configuration |

Each figure shows electricity and hydrogen for one scenario, with one column per planning horizon. The figures are only
created for the NT scenario and for 2030 and 2040, as the Market Model Outputs do not cover the other cases.

Consider the following when reading the figures:

* Load shedding is excluded per zone: a zone does not count in the hours when its price reaches 98% of the load
  shedding price. The other zones still count in these hours.
* The mean of a curve differs from the Pan-EU average in the price figures. It is the time average of the hourly
  EU27 prices, whereas the price tables average the time-averaged prices of the Pan-EU zones.
* The Market Model Outputs are only available for climate year 2009. For other climate years, the figures compare
  two different weather years.

### Outputs

Example of indicators extracted from `power_generation_cy2009_s_all___all_years.csv` by countries
for the NT scenario with hourly resolution:

| Carrier | sMPE | sMAPE | sMdAPE | RMSLE | Growth Error | Missing countries | reference | version |
|---|---|---|---|---|---|---|---|---|
| **Coal + other fossil (incl. biofuels)** | 0.3 | 0.76 | 0.25 | 8.92 | -1.87 | 0 | TYNDP 2024 Market Model Outputs | v0.7.1 |
| **Hydro (exc. pump storage)** | 0.01 | 0.03 | 0.0 | 0.06 | 0.02 | 0 | TYNDP 2024 Market Model Outputs | v0.7.1 |
| **Hydrogen** | -0.93 | 1.19 | 1.21 | 6.0 | -0.51 | 1 | TYNDP 2024 Market Model Outputs | v0.7.1 |
| **Methane (incl. biofuels)** | -0.21 | 0.34 | 0.17 | 0.65 | 0.16 | 0 | TYNDP 2024 Market Model Outputs | v0.7.1 |
| **Nuclear** | 0.08 | 0.08 | 0.07 | 0.08 | 0 | 0 | TYNDP 2024 Market Model Outputs | v0.7.1 |
| **Oil (incl. biofuels)** | 0.83 | 1.18 | 0.95 | 10.68 | 0.12 | 0 | TYNDP 2024 Market Model Outputs | v0.7.1 |
| **Other non-res** | -0.23 | 0.31 | 0.06 | 1.16 | 0 | 0 | TYNDP 2024 Market Model Outputs | v0.7.1 |
| **Other res** | 0 | 0 | 0 | 0 | 0 | 0 | TYNDP 2024 Market Model Outputs | v0.7.1 |
| **Solar** | 0 | 0.01 | 0 | 0.02 | 0 | 0 | TYNDP 2024 Market Model Outputs | v0.7.1 |
| **Wind offshore** | -0.1 | 0.11 | 0 | 6.23 | 0.01 | 0 | TYNDP 2024 Market Model Outputs | v0.7.1 |
| **Wind onshore** | 0 | 0 | 0 | 0 | 0 | 0 | TYNDP 2024 Market Model Outputs | v0.7.1 |
| **Demand shedding** | 1.63 | 1.8 | 2.0 | 13.51 | 0.03 | 0 | TYNDP 2024 Market Model Outputs | v0.7.1 |
| **Solar thermal** | — | — | — | — | — | 0 | TYNDP 2024 Market Model Outputs | v0.7.1 |

Example of figure created for the final energy demand for the NT scenario in 2030 with
hourly resolution:

![](img/tyndp/benchmarking_fed_NT_2030.png)

Example of figure including Visualisation Platform data created for the power capacity for
the NT scenario in 2030 with hourly resolution:

![](img/tyndp/benchmarking_power_capacity_NT_2030.png)

Example of figure created for the cross-border flows between countries (focusing on incorrect net direction) for the NT scenario in 2030 with
hourly resolution:

![](img/tyndp/benchmarking_elec_crossborder_NT_2030.png)

Example of figure created for the electricity prices by country for the NT scenario in 2030 with
hourly resolution:

![](img/tyndp/benchmarking_elec_price_NT_2030.png)

Example of figure created for the generation profiles for the DE scenario in 2040 with 45SEG:

![](img/tyndp/benchmarking_gen_profiles_DE_2040.png)

Example of summary indicators extracted from `kpis_s_all__all_years_by_country.csv` for the NT
scenario with hourly resolution:

| Metric | sMPE | sMAPE | sMdAPE | RMSLE | Growth Error | Missing carriers | Missing countries | reference | version |
|---|---|---|---|---|---|---|---|---|---|
| biomass_supply | 0.14 | 0.14 | 0.11 | 0.2 | 0 | 2 | 0 | TYNDP 2024 Scenarios Report | v0.7.1 |
| crossborder_electricity | -0.03 | 0.56 | 0.3 | 2.29 | 0 | 0 | 27 | TYNDP 2024 Market Model Outputs | v0.7.1 |
| crossborder_hydrogen | -0.02 | 0.31 | 0.13 | 0.47 | 0.05 | 0 | 1 | TYNDP 2024 Market Model Outputs | v0.7.1 |
| electricity_demand | 0 | 0 | 0 | 0 | 0 | 0 | 0 | TYNDP 2024 Market Model Outputs | v0.7.1 |
| electricity_demand_shedding_hours | 0.41 | 0.52 | 0 | 6.54 | 0.21 | 0 | 0 | TYNDP 2024 Market Model Outputs | v0.7.1 |
| electricity_price | 0.11 | 0.19 | 0.07 | 0.3 | 0.05 | 0 | 0 | TYNDP 2024 Market Model Outputs | v0.7.1 |
| electricity_price_excl_shed | -0.04 | 0.12 | 0.07 | 0.19 | -0.02 | 0 | 0 | TYNDP 2024 Market Model Outputs | v0.7.1 |
| energy_imports | 0.52 | 0.52 | 0.3 | 1.15 | 0.01 | 1 | 0 | TYNDP 2024 Scenarios Report | v0.7.1 |
| final_energy_demand | 0.11 | 0.11 | 0.09 | 0.15 | 0.01 | 0 | 0 | TYNDP 2024 Scenarios Report | v0.7.1 |
| generation_profiles | — | — | — | — | — | NA | NA | — | v0.7.1 |
| hydrogen_demand | -0.22 | 0.28 | 0 | 2.96 | 0 | 0 | 1 | TYNDP 2024 Market Model Outputs | v0.7.1 |
| hydrogen_demand_shedding_hours | 0.38 | 0.38 | 0 | 5.64 | 0 | 0 | 0 | TYNDP 2024 Market Model Outputs | v0.7.1 |
| hydrogen_price | 0.11 | 0.16 | 0.03 | 0.27 | 0 | 0 | 0 | TYNDP 2024 Market Model Outputs | v0.7.1 |
| hydrogen_price_excl_shed | 0.01 | 0.06 | 0.02 | 0.11 | 0 | 0 | 0 | TYNDP 2024 Market Model Outputs | v0.7.1 |
| hydrogen_supply | -0.15 | 0.38 | 0.13 | 2.05 | 0.06 | 1 | 0 | TYNDP 2024 Market Model Outputs | v0.7.1 |
| methane_demand | -0.1 | 0.17 | 0.16 | 0.21 | 0 | 0 | 0 | TYNDP 2024 Scenarios Report | v0.7.1 |
| methane_supply | 0.1 | 0.1 | 0.1 | 0.1 | 0 | 4 | 0 | TYNDP 2024 Scenarios Report | v0.7.1 |
| power_capacity | 0 | 0 | 0 | 0.01 | 0 | 1 | 0 | TYNDP 2024 Market Model Outputs | v0.7.1 |
| power_generation | 0.28 | 0.51 | 0.05 | 6.99 | 0 | 1 | 1 | TYNDP 2024 Market Model Outputs | v0.7.1 |
| Total (excl. time series) | 0.14 | 0.31 | 0.03 | 1.48 | 0 | 13 | — | — | v0.7.1 |

Example of summary figure created for the NT scenario with hourly resolution:

![](img/tyndp/benchmarking_overview_NT.png)

### Naming conventions

To align naming conventions across data sources, Open-TYNDP uses a mapping table defined in [tyndp_technology_map.csv](https://github.com/open-energy-transition/open-tyndp/blob/master/data/tyndp_technology_map.csv). This table maps the different naming conventions between the Open-TYNDP, various input data sources and benchmarking tables. It contains the following columns:

* **pemmdb_carrier**: Higher level carrier names as listed in the PEMMDB v2.4 dataset.
* **pemmdb_type**: Specific carrier technology type as listed in the PEMMDB v2.4 dataset.
* **pemmdb_hydro_inflows**: Carrier names as listed in the PEMMDB v2.4 hydro inflows dataset.
* **pecd_carrier**: Carrier names as listed in the PECD v3.1 dataset.
* **investment_dataset_carrier**: Carrier names as listed in the TYNDP 2024 investment dataset.
* **tyndp_output_carrier**: Carrier names as listed in the TYNDP 2024 Market Model output files.
* **tyndp_report_carrier**: Carrier names as listed in the TYNDP 2024 Scenarios Report.
* **tyndp_vp_carrier**: Carrier names as listed on the TYNDP 2024 Visualization Platform.
* **open_tyndp_carrier**: Open-TYNDP carrier naming convention representing either an energy carrier or a technology, depending on the context.
* **open_tyndp_index**: Open-TYNDP technology naming convention found in the component index.
* **open_tyndp_nice_name**: Open-TYNDP nice names for better readability and aggregation of technologies for reporting purposes.
* **benchmarking_capacity**: Naming convention for the benchmarking framework's `power_capacity` table.
* **benchmarking_generation**: Naming convention for the benchmarking framework's `power_generation` table.
* **benchmarking_generation_profiles**: Naming convention for the benchmarking framework's `generation_profiles` table.
* **benchmarking_fed**: Naming convention for the benchmarking framework's `final_energy_demand` table.
* **benchmarking_elec_demand**: Naming convention for the benchmarking framework's `electricity_demand` table.
* **benchmarking_ch4_demand**: Naming convention for the benchmarking framework's `methane_demand` table.
* **benchmarking_h2_demand**: Naming convention for the benchmarking framework's `hydrogen_demand` table.
* **benchmarking_ch4_supply**: Naming convention for the benchmarking framework's `methane_supply` table.
* **benchmarking_h2_supply**: Naming convention for the benchmarking framework's `hydrogen_supply` table.
* **benchmarking_biomass_supply**: Naming convention for the benchmarking framework's `biomass_supply` table.
* **benchmarking_energy_imports**: Naming convention for the benchmarking framework's `energy_imports` table.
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
`cba/validation/{planning_horizons}/summary_benchmark_{planning_horizons}.png`, shows these values by project type,
with the accuracy indicators of `kpis_all_years.csv`. It is only drawn for 2030 and 2040.
For a climate-year collection, the Open-TYNDP values are the [averaged indicators](#averaged-indicators).

### Per Climate Year

Indicators are first benchmarked for each individual climate year run (e.g. CY2009, CY2008,
CY1995). This allows deviations to be traced to specific weather conditions and isolates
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
