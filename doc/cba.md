<!-- SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp> -->
<!-- SPDX-License-Identifier: CC-BY-4.0 -->

# Cost-Benefit Analysis (CBA)

The Cost-Benefit Analysis (CBA) evaluates transmission and storage projects by comparing two dispatch-only simulations: a **reference network** (the baseline grid) and a **project network** (the grid with a specific project added or removed). Unlike the Scenario Building (SB) phase, the CBA does not re-optimize capacities; it reuses the SB's solved network, fixes capacities, and runs dispatch-only optimizations.

![Workflow between Scenario Building and CBA](img/tyndp/SB-CBA-workflow-subsequent-h.png)

## CBA Workflow Methodology

The workflow evaluates projects using a **rolling horizon** approach where the full year is divided into sequential weekly windows (168 hourly snapshots each, without overlap). An overview of the CBA rules is documented at [CBA rules](cba_rules.md).

To resolve **myopia**—where the optimizer cannot see beyond the current week and makes suboptimal decisions for seasonal storage (H2, gas, large hydro)—the workflow uses Marginal Storage Values (MSV) derived from a full-year optimization.

The diagram below gives a high-level overview of the CBA workflow. See [CBA rules](cba_rules.md) for rule-level detail.

```mermaid
flowchart TD
    SB(["SB solved network"])
    S1["(1) Create reference grid<br/>fix capacities, align with CBA reference grid"]
    S2["(2) Price stored energy<br/>full-year solve to get Marginal Storage Values"]
    S3["(3) Prepare reference network<br/>MSVs become storage marginal costs,<br/>cut year into rolling horizon windows"]
    S4["(4) Prepare one network per project<br/>TOOT removes it, PINT adds it"]
    S5["(5) Solve dispatch per rolling horizon window<br/>reference network and every project"]
    S6["(6) Compare project with reference<br/>B1-B4 indicators"]
    OUT(["CBA indicators<br/>weighted over representative weather scenarios"])

    SB --> S1 --> S2 --> S3 --> S4 --> S5 --> S6 --> OUT
```

### Network Simplification

The SB network is transformed into a dispatch-ready CBA network:

* **Fixed Capacities:** Capacities are fixed via `n.optimize.fix_optimal_capacities()`.
* **Hurdle Costs:** A cost of 0.01 €/MWh is applied to all DC links.
* **Fuel Capacities:** Primary fuel generator capacities (coal, gas, oil, nuclear) are set to infinity to prevent dispatch from being artificially restricted by fuel-supply limits during peak hours.
* **CO2 Sequestration Stores:** The `co2 sequestered` store capacities are set to infinity, so sequestration is limited only by the `co2_sequestration_limit` global constraint, not by the volume sequestered in SB.
* **Prosumer Nodes:** The prosumer nodes (`low voltage` buses) and the wheeling charges on their `electricity distribution grid` links are kept, consistent with the SB network.
* **Flexible Demand:** EV charging, V2G and hybrid heat pumps are fixed to their SB dispatch as loads, and the behind-the-meter generation is merged into the prosumer load, like the native demand of the CBA market model.

### Reference Network

The simplified network is extended to form the CBA reference baseline by adding all TOOT project capacities. This ensures the reference and MSV extraction operate on the same topology.

### MSV Extraction

The reference network is solved with **perfect foresight** (entire year, single LP). It applies the Scenario Building constraints, including the weekly hydro energy limits. This exposes the shadow prices (`mu_energy_balance`) of energy balance constraints, representing the **Marginal Storage Value (MSV)**—the opportunity cost of stored energy at that moment.

### Rolling Horizon Preparation

The reference network and MSV results are combined through six transformations:

* **(a) Initial storage state:** Seasonal components have their initial state set to the perfect foresight solution's last-snapshot value.
* **(b) Disable cyclicity:** Short-term storage (battery) keeps cyclicity, while seasonal units (H2, gas, hydro) have it disabled, guided instead by MSVs.
* **(c) Treat global constraints:** Each Scenario Building global constraint is matched by name against the patterns in `cba: global_constraints`. `keep` applies the constraint in each window as in Scenario Building, `drop` removes it, and `budget` limits each window to the perfect foresight value of its snapshots. `price` removes it and charges its perfect foresight dual as marginal cost of the contributing links, so that the constraint's shadow price enters the dispatch and the indicators. Use `price` only if the constraint, and not the link capacity, limits these links in the perfect foresight dispatch; otherwise the dual is not unique. A constraint that matches no pattern or several patterns raises an error.
* **(d) Disable annual volume limits:** Annual budgets for biomass/biogas are distributed proportionally to the perfect foresight dispatch.
* **(e) Apply MSV:** The `mu_energy_balance` time series is written into the `marginal_cost` of storage components, except for cyclic carriers and the pinned carriers in `storage.soc_boundary_carriers`.
* **(f) Hydro Pinning:** Large hydro reservoirs are pinned to their perfect-foresight state-of-charge values at window boundaries to guide dispatch where duals are near-zero.

### Solve

The prepared network is solved for the **Reference** baseline and then for each **Project**. Projects are evaluated using either **TOOT** (Take Out One at a Time) or **PINT** (Put IN at a Time) methods.

The MSV extraction and the rolling horizon solves apply the PEMMDB must-run of conventional thermal power plants as a soft constraint with the penalty `conventional: tyndp_must_run_penalty`, as in Scenario Building. For the NT scenario, the penalty is raised to `cba: market_model_corrections: must_run_penalty` (1000 €/MWh_e), as the CBA market model keeps the must-run in practically all hours. This exceeds the short-run marginal cost of all must-run plants (at most about 930 €/MWh_e) and stays below the CBA load shedding cost of 3000 €/MWh, so plants keep their must-run unless it would cause load shedding. Other Non-RES price bands are then dispatched at their PEMMDB offer price, which includes their CO2 cost, and bands with an offer price of 0 get their PEMMDB profile as must-run. Their emissions stay in the CO2 balance. Both adjustments need no market model outputs and therefore also apply to 2030. See [Must-run](sb.md#must_run).

## CBA Indicators

Indicators are computed as the difference in system costs and emissions between the reference and project dispatch solutions.

* **B1: Social Economic Welfare (SEW):** Quantifies the change in operational system costs (socio-economic welfare).
* **B2: Social costs of CO2 emissions:** Calculates the impact using societal cost assumptions (low, central, high).
* **B3: RES integration costs:** Tracks changes in renewable capacity, generation, and avoided curtailment.
* **B4: Non-direct greenhouse emissions:** Quantifies pollutants (NOx, SO2, PM, etc.) using fuel consumption multipliers.

B1 excludes the wheeling charges of the electricity distribution grid, since network tariffs are transfers between consumers and grid operators rather than resource costs. B2 and B4 include the generation on prosumer nodes.

## Configuration

CBA settings are defined in the `cba` section of the configuration file. You can refer to
the [configuration](configuration.md) page for a more comprehensive list of available PyPSA-Eur
and Open-TYNDP configuration options.

### Project Selection

* `planning_horizons`: Selects horizons (e.g., 2030, 2040).
* `projects`: Defines project identifiers (e.g., `t1-t35`).
* `cba_scenario_input`: If `use_presolved` is true, the workflow retrieves pre-solved SB networks from an archive. Currently, the archive holds one weather scenario per planning horizon, so `use_presolved` raises an error with the weather-scenario runs.

!!! warning

    We recommend always running the CBA workflow with the latest pre-solved SB networks, which is what the
    default `data:open_tyndp_prelim:version: latest` selects. `cba_scenario_input:sb_version`
    overrides this version for CBA only, also per scenario. A pre-solved version may no longer match
    what a newer workflow expects, and nothing checks for that mismatch. From v0.10 onwards, the
    model follows the TYNDP 2026 cycle. From v0.11 onwards, `hydro-reservoir` and `hydro-pondage`
    are modelled as Stores instead of StorageUnits, so the CBA accepts only pre-solved networks from v0.11 onwards.
    Earlier releases remain retrievable for the [`launch_presolved_explorer`](sb_rules.md#rule-launch_presolved_explorer) rule.
    They contain only the 2030 and 2040 networks, so set `planning_horizons` to `[2030, 2040]` to use them.
    If you encounter errors, please [report them](https://github.com/open-energy-transition/open-tyndp/issues)
    and fall back to the code of the latest release, which is what the networks were produced with (e.g.
    pre-solve `0.10` with the `v0.10` tag). For doing so, open a terminal in your open-tyndp folder and run e.g.:

    ```bash
    git fetch --tags
    git checkout v0.10
    ```

    The pre-solved networks also assume the default settings of `config.tyndp.yaml` and `config.hpc.yaml`, 
    so a deviating config can leave the SB and CBA assumptions out of alignment.

### Rolling Horizon Settings

* `storage.cyclic_carriers`: Carriers that remain cyclic within each weekly window. These are short-term stores whose energy balances within a week: batteries. The EV fleet stores are fixed to their Scenario Building dispatch in `simplify_sb_network`.
* `storage.soc_boundary_carriers`: Carriers pinned at window boundaries. These carriers receive no MSV.
* `storage.soc_boundary_projects`: Storage projects pinned at window boundaries. By default, a new PINT storage project is cyclic within each weekly window and receives no MSV, so it cannot move energy from one week to the next. With `enable: true`, the reference network with the project added is solved over the full year, and the project store is pinned to the levels of this solution. All other stores keep the MSVs and pinned levels of the reference. `projects` selects the projects, e.g. `[s1004]`, or `all`. Projects whose carrier is in `storage.cyclic_carriers` stay cyclic. Each selected project takes one extra full-year optimisation per planning horizon and weather scenario, so we recommend it only for a few projects.
* `msv_extraction.resolution`: Controls temporal resolution for the MSV solve, with the same structure as `clustering.temporal` (e.g., `resolution: {averaging: 24h}`).

## Weather Scenarios

The CBA runs on the weather-scenario runs of Scenario Building (see
[`representative_weather_scenarios_tyndp`](configuration.md#representative_weather_scenarios_tyndp_cf)):
each run `{scenario}/{horizon}/ws{ws:03d}` (e.g. `NT/2030/ws003`) solves its own reference and
project networks from its own SB network, for the CBA planning horizons that are among its
planning horizons. The project data, the TYNDP indicators and the processed costs are built once
in the directory of the scenario and shared by its runs.

For each scenario, the project indicators of its runs are weighted with the weights of the
representative weather scenarios (`weight_indicators`). The weighted indicators have the same
format as the indicators of a run, with `wscenario: weighted`, and the scenario's combined
indicators and benchmark plots are made from them:

```
results/NT/2030/ws003/cba/results/2030/                project_{p}_2030.csv, indicators_2030.csv
results/NT/cba/results/2030/weighted/                  weighted project_{p}_2030.csv
results/NT/cba/results/2030/                           indicators_2030.csv from the weighted indicators
results/NT/cba/validation/2030/                        benchmark plots, weighted
results/NT/cba/validation/kpis_all_years.csv           accuracy indicators per horizon and over all horizons, weighted
results/NT/cba/validation/project_values_all_years.csv compared values behind the accuracy indicators, weighted
results/NT/cba/graphs/all/                             spread across the weather-scenario runs
```

`run.name` selects either a scenario with all its weather-scenario runs or a single run, in
`config/config.tyndp.yaml` or via command line:

```console
$ pixi run tyndp-cba --config run='{"name":"NT/2030/ws003"}'
```

The weighted results of a scenario are only made if all its weather-scenario runs are selected.

!!! tip

    If too many parallel jobs cause out-of-memory issues, you can specify your machine's
    physical RAM limit in `profiles/default/config.yaml` for Snakemake to use
    when scheduling jobs:

    ```yaml
    resources:
      mem_mb: 16000
    ```

## Evaluation of custom projects

Custom projects can be evaluated with the CBA workflow, either as **transmission** or **generator** projects.

### Custom transmission projects

Custom PINT transmission projects can be evaluated with the CBA workflow. Each project is defined in `data/cba/custom_projects/transmission_projects.csv` and selected in the configuration. Two types of custom project are supported, depending on whether `project_id` refers to an existing PINT project:

- **Modified projects**: if the combination (`project_id`, `bus0`, `bus1`) matches an existing PINT project, the specified fields overwrite those of that project. Fields left empty retain their original values.

- **New projects**: if `project_id` is not yet used, the entry is added as a new PINT project, modeled as a link.

Every entry must define `project_id`, `bus0`, `bus1` and at least one capacity (`p_nom 0->1` or `p_nom 1->0`), and the resulting combinations must be unique. Entries referring to TOOT projects are not supported and are ignored with a warning. Transmission capacities are in MW.

### Custom generators

Custom generators can also be evaluated with the CBA workflow.

Custom generators are never assessed on their own: each one is grouped with either a transmission or a storage project, which it is added alongside in the same project network. The grouping is expressed by two columns, `project_type` (`t` for transmission, `s` for storage) and `project_id` (the ID of that project), and the generator inherits the assessment method of the project it is grouped with. 

Each project is defined across two files:

- `data/cba/custom_projects/generators_static.csv`: one row per generator, with `project_name`, `project_type`, `project_id`, `generator_name`, `carrier`, `bus`, `p_nom`, `marginal_cost`, `capital_cost` and `efficiency`. `project_type` and `project_id` identify the project the generator is grouped with: `project_type` is `t` for a transmission project or `s` for a storage project, and `project_id` is that project's ID, without the project_type (e.g. `project_type = t`, `project_id = 1106` for transmission project `t1106`). Entries whose `project_type` is neither `s` nor `t` are dropped with a warning, as are entries without a `project_id` or `generator_name`, or whose `bus` does not already exist in the network. Duplicate (`project_type`, `project_id`, `generator_name`) combinations are also dropped. Missing `marginal_cost`, `capital_cost` and `efficiency` default to `0`, `0` and `1` respectively.

- `data/cba/custom_projects/generators_dynamic.csv`: time series for the same projects, in wide format with a two-row header and snapshots as the index:
    - **Row 1** identifies the generator: replace the placeholder `<project_type><project_id>_<generator_name>` with the `project_type`, `project_id` and `generator_name` of the corresponding row in the static file, the project_type written directly against the ID and the generator name joined with an underscore (e.g. `t1106_BEI wind`). A project with multiple generators needs one such column group per generator.
    - **Row 2** names the PyPSA `Generator` attribute the column provides, e.g. `p_max_pu`, `p_min_pu`, `efficiency`, `marginal_cost`, `p_set`.

    Only columns whose subset of project_type, project_id and generator_name matches an entry in the static file, and whose attribute is a valid time-varying PyPSA `Generator` input, are kept; everything else (unmatched projects, non-input attributes, fully empty columns) is dropped.

When applied, the project network is searched for a generator with the same `bus` and `carrier` as the entry, and the outcome depends on whether such a generator already exists:

- **The generator already exists**: only its `p_nom` is updated. PINT adds the `p_nom` of the entry to the existing capacity, TOOT subtracts it, and the generator is removed from the network when its capacity reaches zero. Removing more capacity than exists is governed by `cba.negative_toot_capacity`, which either clamps the capacity to zero or raises an error. Every other attribute keeps the value of the existing generator, so `marginal_cost`, `capital_cost`, `efficiency` and the time series of the custom files are ignored for that entry.

- **No such generator exists**: PINT adds a new `Generator` component named `<project_type><project_id>_<generator_name>` at the specified `bus`, using the static `p_nom` and `capital_cost`, with the remaining time-varying attributes taken from the dynamic file where available and falling back to the static value where given, and to the PyPSA default otherwise. If the generator's `carrier` does not yet exist in the network, it is added to the PyPSA network. TOOT has no capacity to remove in this case, so the entry is skipped with a warning and nothing is added.

If several generators share the same `bus` and `carrier`, the first one is updated and a warning is logged.

A filled-in template with a few examples for custom transmission projects and generators are available at `data/cba/custom_projects/examples/`.

A user can optionally provide the same files as `.xlsx` format for each input file; if detected this will take precedence over given csv files.

### Selecting custom projects

Custom projects are injected into the workflow in [`clean_projects`](cba_rules.md#rule-clean_projects-checkpoint), once the project list has been extracted. The set of projects evaluated in the CBA workflow is configured by [`cba.projects`](configuration.md#cba_cf).

## Checkpoint

If you run the CBA workflow for the first time, you might not see a full DAG and instead only see a small number of steps listed in your DAG (including a step called `clean_projects`).

This rule represents a checkpoint in the workflow that first checks how many projects are being asked to run before building out the full DAG.
Specifically, the checkpoint tells the workflow which CBA projects exist, which project IDs to run, and which method applies (TOOT/PINT).

Thus, if you see only a few steps in your DAG, it is because Snakemake has not yet reached the checkpoint to determine the full list of projects to evaluate.
This short DAG is therefore not reflective of the actual number of steps that will run once the checkpoint is passed.

After `clean_projects` finishes and the checkpoint passes, Snakemake can read the cleaned CSV and expand the DAG into concrete jobs, at which point you will see the full set of steps.

To run the workflow only up to the checkpoint, one can use the `pixi run tyndp-checkpoint` command, which executes all steps up to and including the checkpoint.

```console
$ pixi run tyndp-checkpoint
```

After this, you can run the full workflow with `pixi run tyndp-cba` to execute all remaining steps, including those that follow the checkpoint.
