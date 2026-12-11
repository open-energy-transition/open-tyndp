<!-- SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp> -->
<!-- SPDX-License-Identifier: CC-BY-4.0 -->

# Open-TYNDP Scenarios {#scenarios}

The modelling for the reference scenario, National Trends+ (NT+),
and its economic variants, High Economic Variant (HEV) and Low Economic Variant (LEV),
differ in terms of price and demand assumptions.

Here we explain these modelling differences and how these differences have been implemented into open-tyndp.
We discuss the relevant configuration settings and the implications of these implementation decisions.

Background information can be found in the report from ENTSO-E and ENTSOG
[TYNDP 2026 Scenarios Methodology Report](https://2026.entsos-tyndp-scenarios.eu/scenarios-methodology-report/).

## National Trends+

The NT+ scenario is the central scenario of TYNDP 2026. It is derived from the National Trends (NT) dataset, based primarily on the
National Energy and Climate Plans and other official national strategies available at the data collection cut-off date,
to which a gap-filling methodology is applied to ensure consistency with selected EU-level targets.

- Uses predefined final energy demands and generation capacity collected from transmission system operators
- Modelled as a pure dispatch problem, with fixed generation capacities for 2030, 2035, 2040 and 2050
- All energy carriers included in final energy demand, not just electricity and gas (as with TYNDP < 2024)

## Economic Variants (HEV and LEV)

The High Economic Variant (HEV) and Low Economic Variant (LEV) test the NT+ system under higher and lower economic
growth for 2035 and 2040. Installed capacities, the grid and technology costs are those of NT+.

- Electricity (market and prosumer), EV, hydrogen and thermal energy demand profiles are read from the
  `High-Economy` and `Low-Economy` data packages. Demand types without variant data (behind-the-meter fixed load,
  synthetic fuels) use the NT+ profiles.
- EV fleet sizes use the variant `EV_ETM_DATA.xlsx`; the other EV parameters are those of NT+.
- Hydrogen import potentials, prices and profiles are read from the variant `Hydrogen` folder.
- Methane demand is read from the variant Supply Tool workbook. Land transport oil demand, shipping oil share,
  CO2 sequestration potential, domestic e-liquids share, biomass final demand and the solid biomass potential factors
  are derived from the variant Supply Tool workbooks and Scenario Report figures, as for NT+.
- Fossil fuel (gas, coal, lignite, oil, uranium) and CO2 prices are NT+ prices scaled by 1.1 (HEV) and 0.9 (LEV)
  through `adjustments: sector: factor` on the marginal costs of the fuel generators and of the `co2 atmosphere` store.
  Other Non-RES price bands keep their offer prices.
- Aviation demand is scaled with the ratio of the ETM international aviation demand of the variant to NT
  through `adjustments: sector: factor` on `kerosene for aviation` loads.
- Results are benchmarked against the `HEV_TimeSeriesDashboard` and `LEV_TimeSeriesDashboard` output files and
  the economic-variant figures of the Scenario Report.


## Open-TYNDP Implementation

The TYNDP scenarios are defined in `config/config.tyndp.yaml` and `config/scenarios.tyndp.yaml`.

The NT+ scenario is defined in full in `config/config.tyndp.yaml` and the modifications to NT+
to form the two economic variants are defined in `config/scenarios.tyndp.yaml`.

!!! note
    For details on switching from the 2024 to the 2026 cycle, see the [Open-TYNDP cycle migration guide](migration_tyndp_2026.md).

| Config Key | Description |
|---|---|
| `run` | Run naming/prefix and scenario file reference; scenarios enabled. |
| `foresight` | Sets planning foresight to myopic. |
| `tyndp_scenario` | Selects TYNDP scenario code (NT, HEV or LEV). |
| `scenario` | Defines cluster set and planning horizons (2030, 2035, 2040, 2050). |
| `countries` | Lists modeled countries/regions. |
| `wscenarios_tyndp` | Selects the TYNDP 2026 weather scenarios per planning horizon (e.g. `2030: [3, 21, 29]`). |
| `snapshots` | Time span for simulation. The 2009 calendar year is a placeholder for the time index only; the weather data comes from the weather scenarios in `wscenarios_tyndp`. |
| `co2_budget` | Placeholder (empty). |
| `electricity` | Core electricity settings—network base, extendable/conventional/renewable carriers, TYNDP mappings, storage types, renewable capacity estimation toggle, PECD profiles (years/techs), PECD hydro profiles, PEMMDB capacities (years/techs), transmission limit version. |
| `atlite` | Cutout configuration for weather data (extent, resolution, time). |
| `links` | Default link power limits (`p_max_pu`/`p_min_pu`). |
| `transmission_projects` | Enables projects; all source sets disabled. |
| `load` | Demand source and year availability; default gap fill and adjustments disabled. |
| `pypsa_eur` | Carrier-to-component mappings for imported PyPSA-Eur data. |
| `biomass` | Sustainable/unsustainable biomass shares over time. |
| `sector` | Toggles for sector coupling and detailed demand shares; transport/shipping/aviation settings; CO2 sequestration options; fuels and networks; biomass and e-fuels options; imports. |
| `costs` | Overwrites for lifetimes/efficiencies and CO2 price trajectory. |
| `clustering` | Spatial/temporal clustering and network simplification settings. |
| `adjustments` | Optional scaling factors for components; used to scale the biogas and solid biomass potentials to TYNDP values. |
| `solving` | Solver selection and option set (uses HiGHS by default). |
| `plotting` | Thresholds, map projection, balance map settings and factors. |
| `benchmarking` | Enables benchmarking. |
| `cba` | Cost-benefit analysis settings (hurdle costs, horizons, projects, solver options). |

The base config is `config.tyndp.yaml`. The scenario file `scenarios.tyndp.yaml` defines per-scenario override blocks (e.g., NT, HEV, LEV).
When a scenario is selected, its keys are merged onto the base config: matching keys override the base values,
and nested keys override only their sub-keys.

Examples:

- `tyndp_scenario` is overwritten by the scenario's value.
- In HEV/LEV, `planning_horizons` is restricted to 2035 and 2040 and `adjustments.sector.factor` adds the fuel price, CO2 price and aviation demand factors to the base adjustments.
- If a key is not present in the scenario block, the base config value remains unchanged.
