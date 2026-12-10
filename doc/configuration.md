<!-- SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp> -->
<!-- SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur> -->
<!-- SPDX-License-Identifier: CC-BY-4.0 -->


<a id="config"></a>

# Configuration

Open-TYNDP is configured through a set of YAML files that build on each other. Both
Open-TYNDP workflows, [Scenario Building (SB)](sb.md) and [Cost-Benefit Analysis (CBA)](cba.md), are driven by this same set of files. Each file only specifies the options it wants to change, and anything it leaves out falls back to the file below it.

Going from the most general to the most specific, the hierarchy is:
**defaults (`config.default.yaml`, `config/plotting.default.yaml`, `config/benchmarking.default.yaml`) → data source (`data.tyndp.yaml`, optional) → user overrides (`config.yaml`, optional) → run-level config (`config.tyndp.yaml`) → per-scenario overrides (`scenarios.tyndp.yaml`, optional)**

Open-TYNDP inherits the complete PyPSA-Eur configuration surface and adds a TYNDP-specific layer on top, so the options documented in this section span both the general PyPSA-Eur settings and the Open-TYNDP additions.

<a id="defaultconfig"></a>


## Configuration Files

The configuration of an Open-TYNDP run is set from several files. The list below follows the
hierarchy in which they are applied, from the base defaults up to the most specific overrides,
with each layer overriding the ones listed before it:

- **`config/config.default.yaml`**: The base defaults, auto-generated from the configuration
  schema, inherited from PyPSA-Eur and extended by new default open-tyndp configuration options.
  Together with `config/plotting.default.yaml` and `config/benchmarking.default.yaml`, it covers
  every option that can be set and provides a value for each. These files are maintained in the
  repository and should not be edited directly.
- **`config/data.tyndp.yaml`**: An optional data-source layer, loaded on top of the defaults
  when [`data_config: tyndp`](#data_config_cf) is set. It switches the supported datasets to the
  Open-TYNDP archive mirror on Google Cloud Storage (see [Data Sources](sb.md#tyndp_archive)).
- **`config/config.yaml`**: A user's local overrides. This file is not part of the repository
  and is not tracked by git, but Snakemake always picks it up if it exists, which makes it a
  convenient place to keep machine-specific settings without touching the tracked files.
  `config/config.private.template.yaml` can be used as a starting point.
- **`config/config.tyndp.yaml`**: The Open-TYNDP run-level configuration. This is the file
  passed to Snakemake by the `pixi run tyndp-sb` and `pixi run tyndp-cba` entry points via
  `--configfile`, so it overrides all of the layers above for the specified configuration options.
  It activates the TYNDP-specific rules (through [`tyndp_scenario`](#tyndp_scenario_cf)) and sets the model-wide
  choices shared across scenarios, such as the modelled countries, snapshots, foresight mode, 
  and planning horizons.
- **`config/scenarios.tyndp.yaml`**: The per-scenario overrides, applied on top of the
  run-level configuration. `config.tyndp.yaml` points to this file through `run.scenarios.file`
  and switches it on with `run.scenarios.enable: true`. Each named scenario (e.g. `NT`, `HEV`,
  `LEV`, or a climate-year collection) supplies only the settings that differ from the run-level
  configuration and is selected through the `{run}` wildcard. See
  [Scenario Building](sb.md#configuration) and
  [Cost-Benefit Analysis](cba.md#running-single-vs-multiple-climate-years) for how each
  workflow uses these scenarios.

Any option a user sets in a higher layer overrides the value from the layers below it, while
options that are left unset are inherited from the defaults. To try out a change a user therefore only
need to specify the handful of options that differ while everything else falls back to
`config.tyndp.yaml` and the defaults.

Beyond these files, users are free to add configuration files of their own, e.g. `my_config.yaml`,
and pass them explicitly to Snakemake stacked on top of `config.tyndp.yaml`:

```console
$ snakemake -call --configfile config/config.tyndp.yaml config/my_config.yaml
```

Taking all of this together, the order of precedence (highest first) is as follows:

1. Command-line options passed with `--config` (optional)
2. Configuration files passed with `--configfile`, such as `config/config.tyndp.yaml` (optional)
3. The `config/config.yaml` file (optional)
4. The default configuration files `config/config.default.yaml`, `config/plotting.default.yaml`
   and `config/benchmarking.default.yaml`

On top of this, the per-scenario overrides from `config/scenarios.tyndp.yaml` are merged in for
the scenario selected by the `{run}` wildcard. Note that because `config.tyndp.yaml` is passed
with `--configfile`, it takes precedence over `config/config.yaml`; to override a value that
`config.tyndp.yaml` already sets, pass it on the command line with `--config` or edit
`config.tyndp.yaml` directly or via the scenario file `scenarios.tyndp.yaml`.

For each scenario, the fully resolved configuration, the result of merging all layers above with that scenario's overrides, is also stored directly on the solved PyPSA network under `n.meta`. This is the config to check if you want to see exactly what settings produced a given scenario's outcomes.

!!! warning
    In a previous version of PyPSA-Eur (`<=2025.04.0`), a full copy of the created config
    was stored in the `config/config.yaml` file. This is no longer the case. If the
    file exists, snakemake will use it, but no new copy will be created.


## Accessing configuration inside Snakemake

Rules should **not** access the `snakemake.config` object directly because overrides from
`run.scenarios` are only applied through the helpers in `rules/common.smk`:

- `config_provider("electricity", "extendable_carriers")` returns a callable
  that Snakemake evaluates per wildcard combination. This keeps caching fast and
  ensures the right scenario is used.
- `get_config(w)` materialises the fully merged dictionary for a specific set
  of wildcards. Use this sparingly inside Python helper functions that need to
  read several keys at once.

Reusing these helpers guarantees that documentation examples, rule
implementations, and custom extensions all observe the same precedence rules.


## `version` {#version_cf}

Version of Open-TYNDP. Descriptive only.

- **Type:** string
- **Default:** `v0.10`

**YAML Syntax**

```yaml
{{ yaml_section("version") }}
```


## `tutorial` {#tutorial_cf}

Switch to retrieve the tutorial data set instead of the full data set.

- **Type:** boolean
- **Default:** `false`

**YAML Syntax**

```yaml
{{ yaml_section("tutorial") }}
```


## `logging` {#logging_cf}

Configuration for top level `logging` settings.

{{ schema_table("logging") }}

**YAML Syntax**

```yaml
{{ yaml_section("logging") }}
```


## `remote` {#remote_cf}

"Remote" indicates the address of a server used for data exchange, often for clusters and data pushing/pulling.

Configuration for top level `remote` settings.

{{ schema_table("remote") }}

**YAML Syntax**

```yaml
{{ yaml_section("remote") }}
```


## `run` {#run_cf}

It is common conduct to analyse energy system optimisation models for **multiple scenarios** for a variety of reasons,
e.g. assessing their sensitivity towards changing the temporal and/or geographical resolution or investigating how
investment changes as more ambitious greenhouse-gas emission reduction targets are applied.

The `run` section is used for running and storing scenarios with different configurations which are not covered by [wildcards](wildcards.md).
It determines the path at which resources, networks and results are stored.
Therefore, the user can run different configurations within the same directory.

Configuration for top level `run` settings.

{{ schema_table("run") }}

**YAML Syntax**

```yaml
{{ yaml_section("run") }}
```


## `foresight` {#foresight_cf}

[planning_horizons](#planning_horizons_cf) has to be set.

Configuration for `foresight` settings.

- **Type:** enum (`overnight`, `myopic`, `perfect`)
- **Default:** `overnight`

**YAML Syntax**

```yaml
{{ yaml_section("foresight") }}
```

!!! note
    If you use myopic or perfect foresight, define at least two values in the
    top-level [planning_horizons](#planning_horizons_cf) list.

!!! note
    The `foresight` setting cannot vary across scenarios defined in
    `run.scenarios`. It is evaluated at workflow parsing time
    to determine which outputs to include. If you need to compare different
    foresight modes, run them as separate workflows with distinct `run.name`.


## `tyndp_scenario` {#tyndp_scenario_cf}

Configuration for `tyndp_scenario` settings.

- **Type:** enum (`NT`, `HEV`, `LEV`, `false`)
- **Default:** `false`

Scenario configuration of the TYNDP data, which is one of `NT` (National Trends +), `HEV` (High Economic Variant) or `LEV` (Low Economic Variant). `false` disables the TYNDP-specific rules.

!!! warning
    `HEV` and `LEV` are only partially implemented and currently differ from `NT` only in fuel and
    CO2 prices. See [Scenarios](scenarios.md).

**YAML Syntax**

```yaml
{{ yaml_section("tyndp_scenario") }}
```

## `hurdle_costs` {#hurdle_costs_cf}

Configuration for `hurdle_costs` settings.

- **Type:** number
- **Default:** `0.01`

Hurdle cost applied as marginal cost to transmission links (EUR/MWh), used to discourage loop flows. Applied to the electricity and hydrogen grids in Scenario Building and to the DC links in the Cost-Benefit Analysis.

**YAML Syntax**

```yaml
{{ yaml_section("hurdle_costs") }}
```

## `wscenarios_tyndp` {#wscenarios_tyndp_cf}

Configuration for `wscenarios_tyndp` settings.

- **Type:** dict (integer → list of integer)
- **Default:** `{}`

Mapping of planning horizons to the TYNDP 2026 weather scenarios to model, given as the integer suffix of the weather scenario column (e.g. `3` for `WS003`). Only the first entry per horizon is currently used.

**YAML Syntax**

```yaml
{{ yaml_section("wscenarios_tyndp") }}
```

## `launch_explorer` {#launch_explorer_cf}

Configuration for `launch_explorer` settings.

- **Type:** boolean
- **Default:** `false`

Switch to launch the PyPSA-Explorer with the result networks.

**YAML Syntax**

```yaml
{{ yaml_section("launch_explorer") }}
```

## `planning_horizons` {#planning_horizons_cf}

Configure planning horizons at the top level rather than through wildcards.
Provide either a single year (for overnight studies) or a list of investment
years that should be simulated sequentially:

```yaml
planning_horizons: [2030, 2035, 2040, 2050]
```

Configuration for top level `planning_horizons` settings.

- **Type:** list of integer

**YAML Syntax**

```yaml
{{ yaml_section("planning_horizons") }}
```

- Overnight runs require a single value.
- Myopic runs expect strictly ascending values and continue each horizon from
  the previous year's `results/{run}/networks/solved_{horizon}.nc`.
- Perfect foresight also iterates over the list but reuses the previous year's
  `resources/{run}/networks/composed_{horizon}.nc` as the brownfield seed.
- A scenario in `run.scenarios` may restrict `planning_horizons` to a subset of
  the top-level list.

!!! note
    Earlier releases derived planning horizons from `scenario` wildcard
    entries. That block is ignored now; define `planning_horizons` at the top
    level and keep scenario sweeps inside `run.scenarios`. See
    [migration](migration.md) for detailed conversion steps.
    For details on switching from the 2024 to the 2026 cycle, see the [Open-TYNDP cycle migration guide](migration_tyndp_2026.md).

## `representative_weather_scenarios_tyndp` {#representative_weather_scenarios_tyndp_cf}

Representative weather scenarios (WS) of the TYNDP 2026 weather clustering in
`weights` (e.g. `29` for `WS029`), with one weight per weather scenario and planning
horizon, taken from Table 36 of the [TYNDP 2026 Scenarios Methodology Report, Annex
III](https://2026.entsos-tyndp-scenarios.eu/scenarios-methodology-report/annex-iii-weather-year-selection-methodology/).
`select` chooses the modelled weather scenarios per planning horizon: `all` takes
every weather scenario in `weights`, `first` the first one per horizon, and a mapping
such as `{2030: [3, 29]}` an explicit list per horizon.

In a TYNDP config (`tyndp_scenario` set), `run.scenarios` must be enabled, and
every scenario in the scenarios file is split into independent single-horizon
runs `{scenario}/{horizon}/ws{ws:03d}` (e.g. `NT/2030/ws029`), one per
planning horizon and selected weather scenario. `run.name` selects the runs: a
scenario name selects all its runs, the name of a single run only that run.
Weather-independent resources are built once in the directory of the scenario
and shared by its runs, and the benchmark statistics of the runs are weighted per
scenario and planning horizon with the weights, renormalized over the selected
weather scenarios. See [Scenario Building](sb.md).

{{ schema_table("representative_weather_scenarios_tyndp") }}

**YAML Syntax**

```yaml
{{ yaml_section("representative_weather_scenarios_tyndp") }}
```

!!! note
    The CBA workflow (`cba` target) is not adapted to the weather-scenario runs yet.


## `countries` {#countries_cf}

Configuration for `countries` settings.

- **Type:** list of string
- **Default:** `[...]`

**YAML Syntax**

```yaml
{{ yaml_section("countries") }}
```


## `snapshots` {#snapshots_cf}

Specifies the temporal range to build an energy system model for as arguments to [pandas.date_range ](https://pandas.pydata.org/pandas-docs/stable/reference/api/pandas.date_range.html)

Configuration for `snapshots` settings.

{{ schema_table("snapshots") }}

**YAML Syntax**

```yaml
{{ yaml_section("snapshots") }}
```


## `enable` {#enable_cf}

Switches for some rules and optional features.

Configuration for `enable` settings.

{{ schema_table("enable") }}

**YAML Syntax**

```yaml
{{ yaml_section("enable") }}
```


## `co2_budget` {#co2_budget_cf}

Carbon budgets share one schema for all foresight modes. The `relative` flag
selects whether yearly entries inside `upper`/`lower` are interpreted as
fractions of the 1990 baseline (`true`) or absolute GtCO₂/year
(`false`). Enable `upper` and/or `lower` to enforce those caps only for
the explicitly listed years or a total budget across all [planning_horizons](#planning_horizons_cf).

Configuration for `co2_budget` settings.

- **Type:** dict (str -> number)

**YAML Syntax**

```yaml
{{ yaml_section("co2_budget") }}
```


## `electricity` {#electricity_cf}

Configuration for `electricity` settings.

{{ schema_table("electricity") }}

**YAML Syntax**

```yaml
{{ yaml_section("electricity") }}
```


## `atlite` {#atlite_cf}

Define and specify the `atlite.Cutout` used for calculating renewable potentials and time-series. All options except for `features` are directly used as [cutout parameters ](https://atlite.readthedocs.io/en/latest/ref_api.html#cutout).

Configuration for `atlite` settings.

{{ schema_table("atlite") }}

**YAML Syntax**

```yaml
{{ yaml_section("atlite") }}
```


## `renewable` {#renewable_cf}

### `onwind`

Configuration for onshore wind.

{{ schema_table("renewable.onwind") }}

Configuration for offshore wind.

{{ schema_table("renewable.offwind-ac") }}

Configuration for offshore wind.

{{ schema_table("renewable.offwind-dc") }}

Configuration for offshore wind.

{{ schema_table("renewable.offwind-float") }}

Configuration for solar PV.

{{ schema_table("renewable.solar") }}

Configuration for hydropower.

{{ schema_table("renewable.hydro") }}

**YAML Syntax**

```yaml
{{ yaml_section("renewable") }}
```

**YAML Syntax**

```yaml
{{ yaml_section("renewable.offwind-ac") }}
```

**YAML Syntax**

```yaml
{{ yaml_section("renewable.solar") }}
```

**YAML Syntax**

```yaml
{{ yaml_section("renewable.hydro") }}
```

!!! note
    Notes on `capacity_per_sqkm`. ScholzPhd Tab 4.3.1: 10MW/km^2 and assuming 30% fraction of the already restricted
       area is available for installation of wind generators due to competing land use and likely public
       acceptance issues.

!!! note
    The default choice for corine `grid_codes` was based on Scholz, Y. (2012). Renewable energy based electricity supply at low costs
    development of the REMix model and application for Europe. ( p.42 / p.28)


!!! note
    Notes on `capacity_per_sqkm`. ScholzPhd Tab 4.3.1: 10MW/km^2 and assuming 20% fraction of the already restricted
       area is available for installation of wind generators due to competing land use and likely public
       acceptance issues.

!!! note
    Notes on `correction_factor`. Correction due to proxy for wake losses
    from 10.1016/j.energy.2018.08.153
    until done more rigorously in #153


!!! note
    Notes on `capacity_per_sqkm`. ScholzPhd Tab 4.3.1: 170 MW/km^2 and assuming 1% of the area can be used for solar PV panels.
       Correction factor determined by comparing uncorrected area-weighted full-load hours to those
       published in Supplementary Data to Pietzcker, Robert Carl, et al. "Using the sun to decarbonize the power
       sector -- The economic potential of photovoltaics and concentrating solar
       power." Applied Energy 135 (2014): 704-720.
       This correction factor of 0.854337 may be in order if using reanalysis data.
       for discussion refer to this https://github.com/PyPSA/pypsa-eur/issues/285


## `conventional` {#conventional_cf}

Define additional generator attribute for conventional carrier types. If a
scalar value is given it is applied to all generators. However if a string
starting with "data/" is given, the value is interpreted as a path to a csv file
with country specific values. Then, the values are read in and applied to all
generators of the given carrier in the given country. Note that the value(s)
overwrite the existing values.

Configuration for `conventional` settings.

{{ schema_table("conventional") }}

**YAML Syntax**

```yaml
{{ yaml_section("conventional") }}
```


## `lines` {#lines_cf}

Configuration for `lines` settings.

{{ schema_table("lines") }}

**YAML Syntax**

```yaml
{{ yaml_section("lines") }}
```


## `links` {#links_cf}

Configuration for `links` settings.

{{ schema_table("links") }}

**YAML Syntax**

```yaml
{{ yaml_section("links") }}
```


## `transmission_projects` {#transmission_projects_cf}

Allows to define additional transmission projects that will be added to the base network, e.g., from the TYNDP 2020 dataset. The projects are read in from the CSV files in the subfolder of `data/transmission_projects/`. New transmission projects can be added in a new subfolder of transmission projects while extending the list of `transmission_projects` in the `config.yaml`. The CSV files in the project folder should have the same columns as the CSV files in the template folder `data/transmission_projects/template`.

Configuration for `transmission_projects` settings.

{{ schema_table("transmission_projects") }}

**YAML Syntax**

```yaml
{{ yaml_section("transmission_projects") }}
```


## `transformers` {#transformers_cf}

Configuration for `transformers` settings.

{{ schema_table("transformers") }}

**YAML Syntax**

```yaml
{{ yaml_section("transformers") }}
```


## `load` {#load_cf}

Configuration for `load` settings.

{{ schema_table("load") }}

**YAML Syntax**

```yaml
{{ yaml_section("load") }}
```


## `pypsa_eur` {#pypsa_eur_cf}

Only used for sector-coupling studies.

Carriers of the electricity-only network that are kept per component type when
the sector-coupling components are added. Components with other carriers, for
example conventional generators, are removed and re-added in their
sector-coupled form.

{{ schema_table("pypsa_eur") }}

**YAML Syntax**

```yaml
{{ yaml_section("pypsa_eur") }}
```

## `energy` {#energy_cf}

Only used for sector-coupling studies.

Configuration for `energy` settings.

{{ schema_table("energy") }}

**YAML Syntax**

```yaml
{{ yaml_section("energy") }}
```

!!! note
    Only used for sector-coupling studies.


## `biomass` {#biomass_cf}

- Manure solid, liquid
- Residues from landscape care
- Bioethanol barley, wheat, grain maize, oats, other cereals and rye
- Sugar from sugar beet
- Miscanthus, switchgrass, RCG
- Willow
- Poplar
- Sunflower, soya seed
- Rape seed
- Fuelwood residues
- FuelwoodRW
- C&P_RW
- Secondary Forestry residues - woodchips
- Sawdust
- Municipal waste
- Sludge

Configuration for `biomass` settings.

{{ schema_table("biomass") }}

**YAML Syntax**

```yaml
{{ yaml_section("biomass") }}
```

!!! note
    Only used for sector-coupling studies.

    The list of available biomass is given by the category in [ENSPRESO_BIOMASS](https://cidportal.jrc.ec.europa.eu/ftp/jrc-opendata/ENSPRESO/ENSPRESO_BIOMASS.xlsx), namely:

    - Agricultural waste


## `solar_thermal` {#solar_thermal_cf}

Only used for sector-coupling studies.

Configuration for `solar_thermal` settings.

{{ schema_table("solar_thermal") }}

**YAML Syntax**

```yaml
{{ yaml_section("solar_thermal") }}
```

!!! note
    Only used for sector-coupling studies.


## `existing_capacities` {#existing_capacities_cf}

Only used for sector-coupling studies. The value for grouping years are only used in myopic or perfect foresight scenarios.

In myopic and perfect foresight runs, [compose_network][] merges the historical
assets stored in `resources/powerplants.csv` into `networks/composed_{horizon}.nc`
at the first planning horizon, which also serves as the base year for existing
capacities.

Configuration for `existing_capacities` settings.

{{ schema_table("existing_capacities") }}

**YAML Syntax**

```yaml
{{ yaml_section("existing_capacities") }}
```

!!! note
    Only used for sector-coupling studies. The value for grouping years are only used in myopic or perfect foresight scenarios.


## `sector` {#sector_cf}

Only used for sector-coupling studies.

??? note "Details"

    Configuration for `sector` settings.

    {{ schema_table("sector") | indent(4) }}


**YAML Syntax**

```yaml
{{ yaml_section("sector") }}
```


!!! note
    Only used for sector-coupling studies.


## `industry` {#industry_cf}

Only used for sector-coupling studies.

Configuration for `industry` settings.

{{ schema_table("industry") }}

**YAML Syntax**

```yaml
{{ yaml_section("industry") }}
```

!!! note
    Only used for sector-coupling studies.


## `costs` {#costs_cf}

Configuration for `costs` settings.

{{ schema_table("costs") }}

**YAML Syntax**

```yaml
{{ yaml_section("costs") }}
```


## `clustering` {#clustering_cf}

use `min` in `p_nom_max:` for more conservative assumptions.

Configuration for `clustering` settings.

{{ schema_table("clustering") }}

**YAML Syntax**

```yaml
{{ yaml_section("clustering") }}
```

!!! tip
    use `min` in `p_nom_max:` for more conservative assumptions.


## `adjustments` {#adjustments_cf}

Configuration for top-level adjustments key.

{{ schema_table("adjustments") }}

**YAML Syntax**

```yaml
{{ yaml_section("adjustments") }}
```


## `solving` {#solving_cf}

Configuration for `solving` settings.

{{ schema_table("solving") }}

**YAML Syntax**

```yaml
{{ yaml_section("solving") }}
```


## `data_config` {#data_config_cf}

Selects a pre-defined data configuration file to load. When set, the workflow looks for
`config/data.{data_config}.yaml` and loads it as an additional configuration layer on top of
the defaults, before any user `config/config.yaml` overrides.

This is the recommended way to switch between data source strategies. For example, to use
Open-TYNDP's own data archive on Google Cloud Storage (see [tyndp_archive](sb.md#tyndp_archive)), run:

```console
pixi run tyndp-sb --config data_config=tyndp
```

or set it permanently in `config/config.tyndp.yaml` (applied to all TYNDP runs):

```yaml
data_config: tyndp
```

This loads `config/data.tyndp.yaml`, which sets all supported datasets to `tyndp-archive`
as their source.

**YAML Syntax**

```yaml
{{ yaml_section("data_config") }}
```


## `data` {#data_cf}

Controls which versions of input data are used for building the model.
Versions that are available for each dataset can be found in the following files: `data/versions.csv` for generic PyPSA-Eur data, and `data/tyndp_versions.csv` for TYNDP-specific data.
By default, we retrieve the `latest` supported version for each dataset from an archive source
(`data.pypsa.org`).
This means that when upgrading between Open-TYNDP versions, new versions of input data may also be downloaded and used.
To freeze a model to a specific version of input data, you can set a specific version in the `version` field for each dataset to one specific version as listed in `data/versions.csv` or `data/tyndp_versions.csv`.

Some datasets support `primary` or `build` as a source option, meaning that the data can be retrieved from the original
data source or build it from the latest available data.
Datasets that are mirrored to the Open-TYNDP data store on Google Cloud Storage also support `tyndp-archive` as a source
(see [tyndp_archive](sb.md#tyndp_archive)).
See the `data/versions.csv` and `data/tyndp_versions.csv` files for all available datasets and their sources/versions that are supported.

In your own project, you can define additional version files to modify the contents of `data/tyndp_versions.csv`.
See the [data versioning documentation](data_sources.md#managing_data_versions) for more details.

The [`local_cache`](retrieve.md#local_cache) settings are separate to the per-dataset source selection. Enabling
`local_cache` collapses the retrieval layout from `data/{dataset}/{source}/{version}` to
`{local_cache.directory}/{dataset}/{version}` and switches retrieval off, so the workflow reads whatever the
cache already holds; `fill` turns retrieval back on so the cache can be populated, and is what
the `collect-data` tasks add on the command line. A run reading the cache contacts no remote
URL and so works without network access; see [Filling the cache with network access](retrieve.md#local_cache_online) and
[Reading the cache without network access](retrieve.md#local_cache_offline).

??? note "Configuration for `data` settings."

    {{ schema_table("data") | indent(4) }}


**YAML Syntax**

```yaml
{{ yaml_section("data") }}
```


## `overpass_api` {#overpass_api_cf}

Configuration for `overpass_api` settings.

{{ schema_table("overpass_api") }}

**YAML Syntax**

```yaml
{{ yaml_section("overpass_api") }}
```



## `plotting` {#plotting_cf}

Configuration for `plotting` settings, used to style post-processing summaries, static
and interactive maps, and timeseries plots.

{{ schema_table("plotting") }}

**YAML Syntax**

```yaml
{{ yaml_section("plotting", source="plotting") }}
```


## `benchmarking` {#benchmarking_cf}

!!! note
    Schema table not yet available for `benchmarking` (tracked separately from the main configuration schema).

**YAML Syntax**

```yaml
{{ yaml_section("benchmarking", source="benchmarking.default.yaml") }}
```


## `cba` {#cba_cf}

Cost-Benefit Analysis (CBA) configuration for evaluating TYNDP transmission and
storage projects using TOOT (Take One Out at a Time) and PINT (Put In at a Time)
methodologies.

{{ schema_table("cba") }}

**YAML Syntax**

```yaml
{{ yaml_section("cba") }}
```

