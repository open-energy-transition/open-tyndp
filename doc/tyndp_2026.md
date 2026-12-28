<!-- SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp> -->
<!-- SPDX-License-Identifier: CC-BY-4.0 -->

# TYNDP 2026 data
If you used Open-TYNDP for the TYNDP 2024 cycle, see the [Open-TYNDP cycle migration guide](migration_tyndp_2026.md).


The TYNDP 2026 data is downloaded and extracted using the `retrieve_tyndp_2026`, `retrieve_tyndp_2026_cba` and `retrieve_tyndp_pecd` rules. Originally published by ENTSO-E and ENTSOG under
Creative Commons Attribution 4.0 International License (CC-BY 4.0).
The original data files can be found under <https://2026.entsos-tyndp-scenarios.eu/download/>.
The `{version}`, `{pecd_version}` and `{pecd_prebuilt_version}` placeholders refer to the dataset versions listed in `data/tyndp_versions.csv`.

## `Demand`

- **Source:** TYNDP 2026 Scenarios, <https://2026.entsos-tyndp-scenarios.eu/download/>
- **Link:** `https://storage.googleapis.com/open-tyndp-data-store/2026/{version}/inputs/Demand.zip`
- **Description:** Contains hourly electricity, hydrogen, synthetic fuel, behind-the-meter, EV fleet and thermal (hydrogen and methane) demand profiles by node and weather scenario, for 2030, 2035, 2040 and 2050.

## `Electric-Vehicle`

- **Source:** TYNDP 2026 Scenarios, <https://2026.entsos-tyndp-scenarios.eu/download/>
- **Link:** `https://storage.googleapis.com/open-tyndp-data-store/2026/{version}/inputs/Electric-Vehicle.zip`
- **Description:** Contains the passenger EV fleet inputs: EV stock and demand, market zone, flexible fleet and V2G shares, charging station and battery parameters, and availability, driving and minimum state of charge profiles.

## `Heat`

- **Source:** TYNDP 2026 Scenarios, <https://2026.entsos-tyndp-scenarios.eu/download/>
- **Link:** `https://storage.googleapis.com/open-tyndp-data-store/2026/{version}/inputs/Heat.zip`
- **Description:** Contains coefficient of performance (COP) profiles per planning horizon and the hybrid heat pump parameters (heat pumps and methane or hydrogen boilers).

## `Hydro-Inflow`

- **Source:** TYNDP 2026 Scenarios, <https://2026.entsos-tyndp-scenarios.eu/download/>
- **Link:** `https://storage.googleapis.com/open-tyndp-data-store/2026/{version}/inputs/Hydro-Inflow.zip`
- **Description:** Contains PECD v4.2 hydro inflow time series and hydro constraints per weather scenario, for 2030, 2035, 2040 and 2050.

## `Hydrogen`

- **Source:** TYNDP 2026 Scenarios, <https://2026.entsos-tyndp-scenarios.eu/download/>
- **Link:** `https://storage.googleapis.com/open-tyndp-data-store/2026/{version}/inputs/Hydrogen.zip`
- **Description:** Contains hydrogen storage parameters, steam methane reforming (SMR and SMR+CCS) assets, hydrogen import generators and profiles, and synthetic fuel lines and generator properties.

## `Line-data`

- **Source:** TYNDP 2026 Scenarios, <https://2026.entsos-tyndp-scenarios.eu/download/>
- **Link:** `https://storage.googleapis.com/open-tyndp-data-store/2026/{version}/inputs/Line-data.zip`
- **Description:** Contains the electricity and hydrogen reference grids and the wheeling charges.

## `Nodes`

- **Source:** TYNDP 2026 Scenarios, <https://2026.entsos-tyndp-scenarios.eu/download/>
- **Link:** `https://storage.googleapis.com/open-tyndp-data-store/2026/{version}/inputs/Nodes.zip`
- **Description:** Contains a list of electricity and hydrogen nodes.

## `PEMMDB_2.X`

- **Source:** TYNDP 2026 Scenarios, <https://2026.entsos-tyndp-scenarios.eu/download/>
- **Link:** `https://storage.googleapis.com/open-tyndp-data-store/2026/{version}/inputs/PEMMDB_2.X.zip`
- **Description:** Contains the PEMMDB 2.X installed generation and storage capacities, must-run constraints and technical parameters per node, for 2030, 2035, 2040 and 2050.

## `PECD/PECD_{pecd_version}`

- **Source:** TYNDP 2026 Scenarios, <https://2026.entsos-tyndp-scenarios.eu/download/>
- **Link:** `https://storage.googleapis.com/open-tyndp-data-store/PECD/PECD_{pecd_version}.zip`
- **Description:** Contains hourly PECD v4.2 capacity factor time series for Solar PV rooftop,
  Solar PV utility, Onshore Wind, Offshore Wind and Solar CSP.

## `PECD/PECD_{pecd_prebuilt_version}`

- **Source:** TYNDP 2026 Scenarios, <https://2026.entsos-tyndp-scenarios.eu/download/>
- **Link:** `https://storage.googleapis.com/open-tyndp-data-store/PECD/PECD_{pecd_prebuilt_version}.zip`
- **Description:** Contains pre-built hourly PECD v4.2 capacity factor time series for weather scenarios WS003, WS021, WS029, WS032, WS037, WS059, WS065, WS071, WS077, WS091, WS092 and WS106, covering Solar PV rooftop, Solar PV utility, Onshore Wind, Offshore Wind and Solar CSP.

## `Supply-Tool`

- **Source:** TYNDP 2026 Scenarios, <https://2026.entsos-tyndp-scenarios.eu/download/>
- **Link:** `https://storage.googleapis.com/open-tyndp-data-store/2026/{version}/outputs/Supply-Tool.zip`
- **Description:** Contains the TYNDP 2026 Supply Tool, with one workbook per scenario (NT+, HEV and LEV).

## `NT+_TimeSeriesDashboard`

- **Source:** TYNDP 2026 Scenarios, <https://2026.entsos-tyndp-scenarios.eu/download/>
- **Link:** `https://storage.googleapis.com/open-tyndp-data-store/2026/{version}/outputs/NT+_TimeSeriesDashboard.zip`
- **Description:** Contains the hourly market model outputs of the NT+ scenario, one file per country, for each planning horizon and weather scenario. Used for benchmarking and to build the nuclear availability profiles: the hourly nuclear generation of the `E-Market` sheet is divided by the installed capacity of the `Installed Capacity` sheet, and the daily maximum is retained to account for maintenance schedules and forced outages. The maximum only covers hours in which the `Marginal Cost` of the market node exceeds the nuclear operating cost plus 1 EUR/MWh_e, since a lower output in the other hours is a price decision.

## `TYNDP_2026_Scenario_Report_Data_Figures.xlsx`

- **Source:** TYNDP 2026 Scenarios, <https://2026.entsos-tyndp-scenarios.eu/download/>
- **Link:** `https://storage.googleapis.com/open-tyndp-data-store/2026/{version}/additional/TYNDP_2026_Scenario_Report_Data_Figures.xlsx`
- **Description:** Contains the data used to produce the figures in the TYNDP 2026 Scenarios Report. Used for benchmarking.

## `cutout/{version}/europe-grid`

- **Source:** Open-TYNDP, generated with [atlite](https://atlite.readthedocs.io)
- **Link:** `https://storage.googleapis.com/open-tyndp-data-store/2026/cutout/{version}/europe-grid.nc`
- **Description:** Grid-only cutout without weather data, replacing the ERA5/SARAH-3 cutouts.
  Weather-dependent inputs come from TYNDP data; the cutout only provides the grid for
  `build_population_layouts` and `build_clustered_population_layouts`. The grid is identical
  to the PyPSA-Eur `europe-*-sarah3-era5` cutouts (v1.0). Generated with:

  ```python
  import atlite

  cutout = atlite.Cutout(
      "europe-grid.nc",
      module="era5",
      x=slice(-12.0, 40.8),
      y=slice(33.0, 72.0),
      dx=0.3,
      dy=0.3,
      time="2013-01-01",
  )
  cutout.data.to_netcdf("europe-grid.nc")
  ```

## `cba_corrections/Line-data.zip`

- **Source:** TYNDP 2026 CBA corrections provided by ENTSO-E, based on the TYNDP 2026 `Line-data.zip` of the scenario building data.
- **Link:** `https://storage.googleapis.com/open-tyndp-data-store/2026/{version}/cba_corrections/Line-data.zip`
- **Description:** Contains the TYNDP 2026 CBA electricity reference grid `ReferenceGrid_Electricity.xlsx`. `clean_projects` assigns TOOT to projects in the reference grid of a planning horizon and PINT to all others.

## `cba/{transmission,storage}_projects_CBA.xlsx`

- **Source:** TYNDP 2026 projects export, <https://tyndp2026.entsoe.eu/projects-map>
- **Link:** `https://storage.googleapis.com/open-tyndp-data-store/2026/{version}/inputs/cba/transmission_projects_CBA.xlsx` and `.../storage_projects_CBA.xlsx`
- **Description:** Contains the TYNDP 2026 transmission projects (sheets `Trans.Projects` and `Trans.Investments`) and storage projects (sheet `Stor.Projects`). Used by `clean_projects` to build the CBA transmission and storage projects. Unlike the TYNDP 2024 export, it has no route lengths and no reference-grid flags.

## TYNDP 2024 data still in use

The TYNDP 2024 CBA project dataset remains an input to `clean_tyndp_indicators`, retrieved by `retrieve_tyndp_cba_projects` in `rules/cba.smk`. The data was published by ENTSO-E and ENTSOG under the Creative Commons Attribution 4.0 International License (CC-BY-4.0).

### `CBA Projects`

- **Source:** TYNDP 2024 Project Sheets, <https://tyndp2024.entsoe.eu/projects-map>
- **Link:** `https://storage.googleapis.com/open-tyndp-data-store/2024/CBA_projects.zip`
- **Description:** Contains 177 transmission and 33 storage projects assessed by TYNDP 2024 in its Cost-Benefit Analysis. The dataset version is listed in `data/tyndp_versions.csv`.

## `Base Case CBA Simulations`

- **Source:** TYNDP 2026 CBA, published for consultation by ENTSO-E
- **Link:** `https://storage.googleapis.com/open-tyndp-data-store/2026/{version}/outputs/cba/TYNDP_2026_Cost-Benefit_Analysis-National_Trends_2035_2040_2050-Market_outputs.zip`
- **Description:** Contains the PLEXOS market model standard output files of the CBA base case for NT 2035, 2040 and 2050, three climate years each. Not yet used by the workflow.

## `TYNDP_2026_Cost-Benefit_Analysis-Project-level_indicators.xlsx`

- **Source:** TYNDP 2026 CBA, published for consultation by ENTSO-E
- **Link:** `https://storage.googleapis.com/open-tyndp-data-store/2026/{version}/outputs/cba/TYNDP_2026_Cost-Benefit_Analysis-Project-level_indicators.xlsx`
- **Description:** Contains the project-level CBA indicators. Not yet used by the workflow.
