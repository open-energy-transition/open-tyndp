<!-- SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp> -->
<!-- SPDX-License-Identifier: CC-BY-4.0 -->

# Scenario Building (SB)

Scenario Building (SB) is the first phase of the Open-TYNDP workflow. Starting from raw
ENTSO-E input datasets, it constructs a sector-coupled European energy system model
and solves a least-cost dispatch optimisation. The solved network produced by SB serves
as the direct input to the [Cost-Benefit Analysis (CBA)](cba.md).

Open-TYNDP implements the [TYNDP 2026 Scenario Building methodology](https://2026.entsos-tyndp-scenarios.eu/scenarios-methodology-report/) as a soft-fork of
[PyPSA-Eur](https://pypsa-eur.readthedocs.io/en/latest/), inheriting its modelling
framework (optimisation structure, network representation, and sector-coupling capabilities)
while replacing specific inputs and assumptions to match TYNDP 2026 reference data.

## Input Data

Most input datasets are publicly available from the [TYNDP 2026 scenarios download page](https://2026.entsos-tyndp-scenarios.eu/download/).
Some inputs currently still come from the [TYNDP 2024 scenarios download page](https://2024.entsos-tyndp-scenarios.eu/download/).
The diagram below shows the TYNDP 2024 data flow. An updated diagram for TYNDP 2026 is not yet available.

![TYNDP 2024 Scenario Building data overview diagram](img/tyndp/data_overview.png)

Public input data from ENTSO-E is used wherever available. Where publicly available data does
not match the fixed values observed in the Market Model output files, the output files are used
as the reference for fixed input assumptions. This applies strictly to exogenous variables that
are not part of the optimisation (e.g. generator maintenance profiles).

The following datasets are ingested and processed by dedicated `build_tyndp_*` Snakemake rules:

**[PEMMDB 2.X](https://2026-data.entsos-tyndp-scenarios.eu/input/model-input/national-trends/PEMMDB_2.X.zip)**

Installed generation and storage capacities, must-run constraints, and per-unit cost
assumptions by country and technology.

**[PEMMDB 2.X Common Data](https://2026-data.entsos-tyndp-scenarios.eu/input/model-input/national-trends/PEMMDB_CommonData.xlsx)**

Provides efficiency and variable O&M parameters for conventional thermal generation.

**[PECD 4.2](https://2026-data.entsos-tyndp-scenarios.eu/input/model-input/national-trends/PECD.zip)**

Hourly capacity factor time series for wind (onshore and offshore) and solar PV, derived
from ERA5 reanalysis data. Profiles are provided per weather scenario and TYNDP bidding zone.

**[Hydro Inflows](https://2026-data.entsos-tyndp-scenarios.eu/input/model-input/national-trends/Hydro-Inflow.zip)**

Daily or weekly inflow time series from PECD 4.2 for run-of-river, pondage, reservoir and pumped storage hydro plants,
used to constrain hydro dispatch across planning horizons. Profiles are provided per weather scenario and TYNDP bidding zone.
Technologies are identified by PECD codes, see the [Copernicus documentation for inflows and acronyms](https://confluence.ecmwf.int/spaces/CKB/pages/540941752/Climate+and+energy+related+variables+from+the+Pan-European+Climate+Database+derived+from+reanalysis+and+climate+projections+v4.2+Product+user+guide+PUG#ClimateandenergyrelatedvariablesfromthePanEuropeanClimateDatabasederivedfromreanalysisandclimateprojectionsv4.2:Productuserguide(PUG)-AcronymsandabbreviationsAcronyms). The technology codes are:
- `HRR`: run-of-river
- `HPI`: pondage
- `HRI`: reservoir
- `HOL`: open-loop pumped storage
- `HCL`: closed-loop pumped storage

The Hydro Constraints files add turbine power limits, reservoir levels and weekly turbine energy limits.
Turbine power limits (`MAX_TURB`, `MIN_TURB`) are hard hourly limits and reservoir levels (`MIN_RES`, `MAX_RES`) hard limits at the last hour of each week.
The weekly turbine energy limits (`MIN_TURB_EN`, `MAX_TURB_EN`) are soft: a deviation costs a penalty per MWh, set per limit in `electricity: pecd_hydro_profiles: penalties`.
The slack is stored in the solved network as `links_t.hydro_{limit}_slack` of the turbine Link at the last snapshot of each week, for turbines that deviate.
Pump limits (`MAX_PUMP`) are not applied, and reservoir levels are skipped where `MIN_RES` equals `MAX_RES` in every week (CH00 pumped storage).
Pumped storage follows the TYNDP convention: the turbine has an efficiency of 1 and the pump carries the full round-trip loss, so stored energy is measured on the turbine side.


**[Demand Profiles](https://2026-data.entsos-tyndp-scenarios.eu/input/model-input/national-trends/Demand.zip)**

Hourly electricity, hydrogen, synthetic fuel, BTM and fixed EV fleet demand profiles by node, for 2030, 2035, 2040
and 2050.

**[Electric Vehicle](https://2026-data.entsos-tyndp-scenarios.eu/input/model-input/national-trends/Electric-Vehicle.zip)**

Passenger EV fleet inputs: national EV stock and demand, market zone, flexible fleet and V2G shares, charging station
and battery parameters, and daily availability, driving and minimum state of charge profiles, for 2030, 2035, 2040 and
2050.

**[Heat](https://2026-data.entsos-tyndp-scenarios.eu/input/model-input/national-trends/Heat.zip)**

Coefficient of performance (COP) profiles and hybrid heat pump parameters (heat pumps and methane or hydrogen boilers),
for 2030, 2035, 2040 and 2050.

**[Line Data](https://2026-data.entsos-tyndp-scenarios.eu/input/model-input/national-trends/Line-data.zip)**

Electricity and hydrogen transmission network topology for the reference grid, incl. ramp rates
and wheeling charges. Electricity and H₂ line data are provided for 2030, 2035, 2040 and 2050.

**[Hydrogen](https://2026-data.entsos-tyndp-scenarios.eu/input/model-input/national-trends/Hydrogen.zip)**

Hydrogen storage parameters, steam methane reforming (SMR and SMR+CCS) capacities, synthetic fuel production capacities
and generator properties, P2G electrolyser capacities, and import pipeline assumptions.

**[Supply Tool](https://2026-data.entsos-tyndp-scenarios.eu/output/Supply-Tool.zip)**

Methane demand and biomass potentials for energy carriers modelled in Open-TYNDP. This is
a scenario output file from the TYNDP 2026 process used as a fixed input. It contains one
workbook per scenario (NT+, HEV and LEV); Open-TYNDP uses the workbook of the selected `tyndp_scenario`.

!!! note
    In the underlying PyPSA-Eur framework, RES profiles, hydro inflows, and demand time series
    can be derived directly from raw weather data without any additional model. The same applies
    to biomass potentials. Open-TYNDP currently uses the provided TYNDP input files for
    comparability with the TYNDP 2026 methodology.

## SB Workflow

The SB workflow transforms raw ENTSO-E input datasets into a solved, sector-coupled PyPSA
network. The key stages are: integrating public input data, constructing the sector-coupled
network, applying TYNDP-specific constraints, solving the dispatch optimisation, visualising results, and running the Open-TYNDP [benchmarking framework](benchmarking.md). An overview of the SB rules is documented at [SB rules](sb_rules.md).

### Network Construction

The PyPSA network is built at **bidding zone / country-level resolution** for the electricity and hydrogen
sectors respectively. Buses represent bidding zones; Interconnectors are modelled as links sized by the net transfer capacities(NTC) from the TYNDP Line Data.

Generator and storage components are attached to bidding zone buses using PEMMDB 2.X capacity data.

### Sector Coupling

Open-TYNDP models the electricity and hydrogen sectors as fully coupled. Cross-sector components include:

* **Electrolysers:** Convert electricity to hydrogen; capacity is fixed per PEMMDB 2.X.
* **Hydrogen fuel cells, CCGTs and OCGTs:** Reconvert hydrogen or methane to electricity.
* **Hydrogen network:** Dedicated H₂ pipelines between H₂ zone buses are included for planning
  horizons from 2030 onward, using TYNDP Line Data. Following the TYNDP hydrogen node list, H₂
  buses are split into Zone 1 (Z1) and Zone 2 (Z2) buses.
* **SMR and SMR+CCS:** Grey and blue hydrogen production capacities from the TYNDP Hydrogen
  data.
* **Synthetic fuels:** E-liquids and SNG are produced from the H₂ Zone 2
  nodes, with capacities from the TYNDP Hydrogen data, or imported at the TYNDP offer price.
* **Demand-side electrification:** Direct electrification of heat and transport end-uses.

### Dispatch Optimisation

The SB optimisation minimises **total system operating cost** subject to:

* Hourly supply-demand balance for each carrier at every bus.
* Transmission capacity constraints.
* No CO₂ budget is applied; emissions are priced at the TYNDP 2026 CO₂ price.
* CO₂ storage limited by the TYNDP 2026 CO₂ sequestration potential.
* Minimum and maximum generation constraints from PEMMDB, including must-run levels and
  scheduled maintenance outages. The must-run is a soft constraint, see
  [Must-run](#must_run).
* Country-level annual hydrogen supply and demand balances.

The problem is formulated as a **linear programme (LP)** and solved with the configured
solver (HiGHS as default as an open-source alternative for lower
temporal resolution runs; other solvers like Gurobi/Mosek are also supported and recommended for high-resolution runs).

Each planning horizon is solved independently using the capacity assumptions fixed for that
horizon. The solved `network.nc` file is retrieved by the CBA workflow as
its starting point. See the [CBA documentation](cba.md) for details.

#### Must-run {#must_run}

The PEMMDB must-run cannot be implemented as a hard constraint. In the TYNDP 2026 Time
Series Dashboard, the hourly output of conventional thermal power plants falls below the
PEMMDB must-run in some hours, see [Calibration of the penalty](#calibration-of-the-penalty).
A hard must-run would therefore force more conventional generation than the TYNDP 2026
dispatch. Open-TYNDP implements the must-run as a soft constraint instead, with a penalty
of 97 €/MWh_e in the TYNDP config.

One rule applies to the PEMMDB must-run of all conventional thermal power plants (fossil,
hydrogen and nuclear), in two layers:

1. **Availability:** the must-run applies to the available capacity,
   `p_min_pu = min(must-run, availability)`, and the availability also caps the maximum
   generation, `p_max_pu = min(maximum generation, availability)`. Only nuclear power plants
   have an availability profile, built from the `NT+_TimeSeriesDashboard` to account for
   maintenance schedules and forced outages, and used only when the TYNDP availability
   profiles are enabled (`conventional: tyndp_availability_profiles`). For fossil and
   hydrogen power plants, the availability is 1, because their output follows the dispatch
   and does not reveal outages. An availability of 1 leaves the PEMMDB profiles unchanged.
2. **Price:** each MWh_e below the must-run costs the penalty set by
   `conventional: tyndp_must_run_penalty`. A plant therefore sheds its must-run when the electricity price falls below its
   short-run marginal cost minus the penalty, see [Soft must-run
   constraint](#soft-must-run-constraint) and [Calibration of the
   penalty](#calibration-of-the-penalty). For nuclear, the penalty never binds in
   practice, as the must-run is only shed at prices below about -81 €/MWh.

##### Soft must-run constraint

When the penalty is positive, a custom constraint replaces the hard lower bound of PyPSA
(`p_min_pu`) for the conventional thermal power plants. Before solving, the must-run moves
from `p_min_pu` to `p_min_pu_soft`, so PyPSA bounds the dispatch of these plants below by 0
only. The custom constraint then restores the must-run, relaxed by a penalised shortfall.

For each plant $l$ and snapshot $t$, let $p_{l,t}$ be the fuel input, $\bar{p}_l$ the
installed capacity on the fuel side (the PEMMDB electric capacity divided by the efficiency
$\eta_l$) and $f_{l,t}$ the must-run after the availability layer. A shortfall $s_{l,t}$
relaxes the must-run:

$$
p_{l,t} + s_{l,t} \geq f_{l,t} \, \bar{p}_l, \qquad 0 \leq s_{l,t} \leq f_{l,t} \, \bar{p}_l.
$$

The shortfall is on the fuel side, so the missing electricity output is $\eta_l \, s_{l,t}$.
With the penalty $P$ and the snapshot weighting $w_t$ in hours, the objective gains

$$
\sum_{l,t} P \, \eta_l \, w_t \, s_{l,t}.
$$

One MWh_e less output saves the short-run marginal cost $c_l$ (fuel, CO₂ and variable
operating cost per MWh_e) and forgoes the electricity price $\lambda_t$. The plant sheds its
must-run when this saving exceeds the penalty:

$$
c_l - \lambda_t > P \quad \Leftrightarrow \quad \lambda_t < c_l - P.
$$

The model holds the shortfall in the variable `Link-must_run_shortfall` and the relaxed
must-run in the constraint `Link-must_run_soft`. After solving, the shortfall is stored in
`n.links_t.must_run_shortfall`, in MW on the fuel side.

##### Calibration of the penalty

The penalty is calibrated on the hourly output in the TYNDP 2026 Time Series Dashboard:

1. For each fossil plant type, zone and year, mark the hours in which the dashboard output is
   on or above the PEMMDB must-run (panel a).
2. Fit the zonal price threshold that best separates these hours from the hours below the
   must-run.
3. Compute the implied penalty as the SRMC (fuel, CO₂ and variable operating cost per MWh_e)
   minus this threshold, for the plant types that hold their must-run in some hours but not all.
4. Set the penalty to the value that best reproduces the hourly dashboard output, close to
   the median of the implied penalties (panel b).

The penalty is an assumption fitted on the TYNDP 2026 outputs for 2030-2050, stable across horizons, and is not confirmed by ENTSO-E.

![Calibration of the must-run penalty on the TYNDP 2026 Time Series Dashboard](img/tyndp/must_run_penalty.png)

## Configuration

SB settings are split across `config/config.tyndp.yaml` (run-level settings) and
`config/scenarios.tyndp.yaml` (scenario-specific overrides). You can refer to
the [configuration](configuration.md) page for a more comprehensive list of available PyPSA-Eur
and Open-TYNDP configuration options.

### Scenarios and Planning Horizons

* `tyndp_scenario`: Selects the TYNDP scenario. Supported values are `NT`
  (National Trends +), `HEV` (High Economic Variant) and `LEV` (Low Economic Variant).
* `planning_horizons`: List of target years to solve (e.g. `[2030, 2035, 2040, 2050]`). Each
  horizon is solved as an independent optimisation.
* `run.name`: Identifies the run and determines the output directory; typically set to
  the scenario/climate-year identifier (e.g. `NT`).
* `launch_explorer`: Whether to launch the [PyPSA Explorer](https://github.com/open-energy-transition/pypsa-explorer) after the model solve within the workflow. Default is `True`.

### Weather Scenarios

Each planning horizon is tied to a TYNDP 2026 weather scenario, which determines the
renewable generation, demand, and hydro inflow profiles used:

* `snapshots`: Defines the modelling time window, e.g.:

  ```yaml
  snapshots:
    start: "2009-01-01"
    end:   "2010-01-01"
    inclusive: "left"
  ```

* `representative_weather_scenarios_tyndp`: Representative weather scenarios per planning horizon and
  their weights in `weights`, selected with `select: all`, `first` or a mapping such
  as `{2030: [3, 29]}`. Each scenario in `run.scenarios` is split into one independent
  single-horizon run `{scenario}/{horizon}/ws{ws:03d}` per planning horizon and selected
  weather scenario (e.g. `NT/2030/ws029`). Weather-independent resources (base network,
  clustering, costs, hydrogen, gas, ...) are built once in the directory of the scenario
  and shared by its runs.

* `atlite.default_cutout`: Grid-only cutout without weather data (`europe-grid`),
  retrieved from `tyndp-archive`. It only provides the spatial grid for the population
  layouts; all weather-dependent inputs come from TYNDP data (PECD, PEMMDB, Heat).
  Additional PyPSA-Eur features that rely on weather variables (e.g. dynamic line rating)
  do not work with the `europe-grid` cutout.

### Solver Settings

* `solving.solver.name`: Solver to use (e.g. `gurobi`, `highs`, or `mosek`).
* `solving.solver_options`: Solver-specific parameters such as optimality gap and
  memory limits.

### Data Sources {#tyndp_archive}

By default, Open-TYNDP retrieves input datasets from `data.pypsa.org` (`archive` source)
or their original primary sources, meaning data is pulled from several different domains. As an alternative, most datasets are also mirrored to a
dedicated Google Cloud Storage bucket (`open-tyndp-data-store`) under the `tyndp-archive`
source. This mirror consolidates downloads to a single URL, which can simplify IT or security approval processes. The Google Cloud Storage requires no account and all files are versioned for reproducibility.

To activate `tyndp-archive` for all supported datasets, set `data_config: tyndp` in any
of the following ways:

- Pass it on the command line:

  ```console
  $ pixi run tyndp-sb --config data_config=tyndp
  ```

- Set it permanently in `config/config.tyndp.yaml` (applied to all TYNDP runs):

  ```yaml
  data_config: tyndp
  ```

- Set it in `config/test/config.tyndp.yaml` for test runs.

This loads `config/data.tyndp.yaml`, which switches all mirrored datasets to `tyndp-archive`.
A small number of archived datasets (`wdpa`, `wdpa_marine`) are not yet available
on the GCS bucket and will still be retrieved from their respective sources.

To see which datasets support `tyndp-archive`, check the `source` column in `data/tyndp_versions.csv`.
See also [`data_config`](configuration.md#data_config_cf) and [`data`](configuration.md#data_cf) in the configuration reference.

Files from any source can also be kept in a [local cache](retrieve.md#local_cache), which 
allows runs without internet access. Enable `local_cache` in `config/config.tyndp.yaml`
and fill the cache once where there is network:

```console
# everything Scenario Building needs
$ python utils/collect_data.py --configfile config/config.tyndp.yaml
# or
$ pixi run collect-data

# everything the CBA needs + required SB retrieves
$ python utils/collect_data.py --cba --configfile config/config.tyndp.yaml
# or
$ pixi run collect-data-cba
```

Either way the script switches retrieval on, so it populates the cache whatever
your own configuration says. The workflow can now be run without network access.

## Running Scenario Building

Before running, make sure you have completed the steps in the [installation guide](installation.md).

Scenarios are defined and modified in `config/scenarios.tyndp.yaml`. The full Scenario Building workflow from raw input data
through to results and launching the
[PyPSA Explorer](https://github.com/open-energy-transition/pypsa-explorer) visualisation runs with a single command:

```console
$ pixi run tyndp-sb
```

!!! tip

    If too many parallel jobs cause out-of-memory issues, you can specify your machine's
    physical RAM limit in `profiles/default/config.yaml` for Snakemake to use
    when scheduling jobs:

    ```yaml
    resources:
      mem_mb: 16000
    ```

You can also launch the `PyPSA-Explorer` on its own, without rerunning the full workflow.

To browse pre-solved SB networks from the latest release, simply run:

```console
$ pixi run launch-presolved-explorer
```

Alternatively, if you have downloaded solved networks yourself, you can point `PyPSA-Explorer` at them directly from within the `open-tyndp` environment shell:

```console
$ pixi shell -e open-tyndp
$ pypsa-explorer path/to/network_2030.nc path/to/network_2040.nc
```

Any explorer instances you launch will close automatically on reboot. To close all running instances yourself at any time, run:

```console
$ pixi run close-explorers
```

!!! tip

    The workflow's dependency graphs can be built by a dedicated rule and saved to `resources/`:

    ```console
    $ pixi run create-tyndp-graphs
    ```
