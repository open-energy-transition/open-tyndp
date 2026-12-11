<!-- SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp> -->
<!-- SPDX-License-Identifier: CC-BY-4.0 -->

# Cost-Benefit Analysis (CBA)

The Cost-Benefit Analysis (CBA) evaluates transmission and storage projects by comparing two dispatch-only simulations: a **reference network** (the baseline grid) and a **project network** (the grid with a specific project added or removed). Unlike the Scenario Building (SB) phase, the CBA does not re-optimize capacities; it reuses the SB's solved network, fixes capacities, and runs dispatch-only optimizations.

![Workflow between Scenario Building and CBA](img/tyndp/SB-CBA-workflow-subsequent-h.png)

## CBA Workflow Methodology

The workflow evaluates projects using a **rolling horizon** approach where the full year is divided into sequential weekly windows (168 hourly snapshots each, with an overlap of 1 snapshot). An overview of the CBA rules is documented at [CBA rules](cba_rules.md).

To resolve **myopia**—where the optimizer cannot see beyond the current week and makes suboptimal decisions for seasonal storage (H2, gas, large hydro)—the workflow uses Marginal Storage Values (MSV) derived from a full-year optimization.

The diagram below shows the full CBA workflow as implemented in `rules/cba.smk`. Dashed boxes and
arrows are conditional; `×N` marks a step that fans out over every selected project.

### Simplified view

Here is a simplified overview of the CBA workflow:

```mermaid
flowchart TD
    SB(["SB solved network"])
    S1["(1) Create reference grid<br/>fix capacities, align with CBA reference grid"]
    S2["(2) Price stored energy<br/>full-year solve to get Marginal Storage Values"]
    S3["(3) Prepare reference network<br/>MSVs become storage marginal costs,<br/>cut year into rolling horizon windows"]
    S4["(4) Prepare one network per project<br/>TOOT removes it, PINT adds it"]
    S5["(5) Solve dispatch per rolling horizon window<br/>reference network and every project"]
    S6["(6) Compare project with reference<br/>B1-B4 indicators"]
    OUT(["CBA indicators<br/>optionally averaged over climate years"])

    SB --> S1 --> S2 --> S3 --> S4 --> S5 --> S6 --> OUT
```

### Detailed view

Here is a more detailed overlook of the CBA workflow, including with rules and small descriptors:

```mermaid
%%{init: { "flowchart": { "useMaxWidth": false } } }%%
flowchart TD

    subgraph RET ["Retrieve"]
        RPS["retrieve_presolved_sb_networks<br/>if use_presolved"]
        RTP["retrieve_tyndp_cba_projects"]
        CTI["clean_tyndp_indicators"]
    end

    SBNET(["SB solved network<br/>one per planning horizon"])
    CLP[["clean_projects (checkpoint)"]]

    subgraph REF ["Build reference network"]
        SIM["simplify_sb_network<br/>fix capacities, hurdle costs"]
        FRX["fix_reference_sb_to_cba<br/>capacity corrections"]
        PRF["prepare_reference"]
    end

    subgraph MSVX ["Marginal Storage Values (MSV)"]
        BMW["build_msv_snapshot_weightings"]
        SMS["solve_cba_msv_extraction<br/>full-year LP, all duals"]
    end

    subgraph RH ["Prepare rolling horizon"]
        PRH["prepare_rolling_horizon<br/>MSVs become marginal costs"]
        PRP["prepare_project ×N<br/>TOOT removes, PINT adds"]
    end

    subgraph SOL ["Solve dispatch (rolling horizon)"]
        SLR["solve_cba_reference_network"]
        SLN["solve_cba_network ×N"]
    end

    subgraph IND ["Indicators and benchmarks"]
        MKI["make_indicators ×N<br/>B1-B4 indicators"]
        CBI["combine_indicators"]
        PLI["plot_indicators"]
        PCB["plot_cba_benchmark ×N"]
        PSB["plot_summary_projects_benchmark"]
    end

    subgraph ENS ["Climate-year ensemble (collection runs)"]
        AVG["average_indicators_per_project_<br/>and_planning_horizon"]
        PWB["plot_weather_benchmark ×N"]
        SIP["summarize_indicators_per_project"]
        SAI["summarize_all_indicators"]
    end

    subgraph COL ["Collect"]
        CCS["collect_cba_scenario"]
        CBA(["rule cba<br/>workflow entry point"])
    end

    RPS -.-> SBNET
    RTP --> CLP
    RTP --> CTI

    SBNET --> SIM
    SIM --> PRF
    FRX --> PRF

    PRF --> BMW
    BMW -.-> SMS
    PRF --> SMS

    PRF --> PRH
    SMS --> PRH

    PRH --> SLR
    PRH --> PRP
    CLP --> PRP
    PRP --> SLN

    SLR --> MKI
    SLN --> MKI
    CLP --> MKI
    CTI --> MKI

    MKI --> CBI
    CBI --> PLI
    MKI --> PCB
    CBI -->|single-scenario run| PSB

    MKI --> AVG
    %% invisible links keep the ensemble stage below the indicator stage
    PSB ~~~ AVG
    PCB ~~~ AVG
    MKI -.-> PWB
    AVG --> SIP
    MKI --> SAI
    AVG -->|collection run| PSB

    PLI --> CCS
    PCB --> CCS
    PSB --> CCS
    PWB -.-> CCS

    CCS --> CBA
    SIP --> CBA
    SAI --> CBA

    classDef checkpoint stroke-width:3px;
    classDef optional stroke-dasharray: 5 5;
    class CLP checkpoint
    class RPS,BMW,PWB optional
```

Two notes about the diagram:

* `clean_projects` is a Snakemake **checkpoint**: it checks how many projects are being requested to run before expanding the rest of the DAG. Hence why a first run shows only a handful of jobs (see [Checkpoint](#checkpoint) below).
* The ensemble stage only materialises for a collection run such as `NT-cyears`. A plain
  single-climate-year run (such as `NT` or `NT-cy2009`) stops at `collect_cba_scenario` (see [Running Single vs Multiple Climate Years](#running-single-vs-multiple-climate-years) below).

### Outputs per stage

Outputs per stage, with `{h}` the planning horizon, `{p}` the project code (e.g. `t4`) and the run
directory `results/tyndp/{run}/` (`resources/tyndp/{run}/` for intermediate files):

| Stage | Output |
| --- | --- |
| `clean_projects` | `resources/.../cba/transmission_projects.csv`, `storage_projects.csv`, `cba_project_methods.csv` |
| `simplify_sb_network` | `resources/.../cba/networks/simple_{h}.nc` |
| `fix_reference_sb_to_cba` | `resources/.../cba/reference_sb_to_cba_{h}.csv` |
| `prepare_reference` | `resources/.../cba/networks/reference_{h}.nc` |
| `solve_cba_msv_extraction` | `resources/.../cba/networks/msv_{h}.nc` |
| `prepare_rolling_horizon` | `resources/.../cba/networks/rl_{h}.nc` |
| `prepare_project` | `resources/.../cba/networks/project_{p}_{h}.nc` (temporary) |
| `solve_cba_reference_network` / `solve_cba_network` | `results/.../cba/networks/reference_{h}.nc`, `project_{p}_{h}.nc` |
| `make_indicators` | `results/.../cba/results/{h}/project_{p}_{h}.csv` |
| `combine_indicators` | `results/.../cba/results/{h}/indicators_{h}.csv` |
| `average_indicators_per_project_and_planning_horizon` | `results/.../cba/results/all/ensemble_indicators_{p}_{h}.csv` |

### Network Simplification

The SB network is transformed into a dispatch-ready CBA network:

* **Fixed Capacities:** Capacities are fixed via `n.optimize.fix_optimal_capacities()`.
* **Hurdle Costs:** A cost of 0.01 €/MWh is applied to all DC links.
* **Fuel Capacities:** Primary fuel generator capacities (coal, gas, oil, nuclear) are set to infinity to prevent dispatch from being artificially restricted by fuel-supply limits during peak hours.

### Reference Network

The simplified network is reconciled with the reference grid defined in the CBA Implementation Guidelines. TOOT projects are already present, since the SB workflow built them; what `prepare_reference` does is apply the per-border capacity deltas computed by `fix_reference_sb_to_cba` on top of the SB build-out, so that the reference network, the MSV extraction and every project variant share one topology.

This correction only applies to the 2035 and 2040 horizons, and only when `tyndp_investment_candidates.patch_sb_with_annexe` is `false`. It is `true` in `config/config.tyndp.yaml`, meaning the investment candidates were already patched during Scenario Building — so under the shipped configuration this step is a pass-through.

### MSV Extraction

The reference network is solved with **perfect foresight** (entire year, single LP). This exposes the shadow prices (`mu_energy_balance`) of energy balance constraints, representing the **Marginal Storage Value (MSV)**—the opportunity cost of stored energy at that moment.

### Rolling Horizon Preparation

The reference network and MSV results are combined through six transformations:

* **(a) Initial storage state:** Seasonal components have their initial state set to the perfect foresight solution's last-snapshot value.
* **(b) Disable cyclicity:** Short-term storage (battery) keeps cyclicity, while seasonal units (H2, gas, hydro) have it disabled, guided instead by MSVs.
* **(c) Remove global constraints:** Annual CO2 and biomass limits are removed as they cannot be enforced consistently in weekly windows.
* **(d) Disable annual volume limits:** Annual budgets for biomass/biogas are distributed proportionally to the perfect foresight dispatch.
* **(e) Apply MSV:** The `mu_energy_balance` time series is written into the `marginal_cost` of storage components.
* **(f) Hydro Pinning:** Large hydro reservoirs are pinned to their perfect-foresight state-of-charge values at window boundaries to guide dispatch where duals are near-zero.

### Solve

The prepared network is solved for the **Reference** baseline and then for each **Project**. Projects are evaluated using either **TOOT** (Take Out One at a Time) or **PINT** (Put IN at a Time) methods.

## CBA Indicators

Indicators are computed as the difference in system costs and emissions between the reference and project dispatch solutions.

* **B1: Social Economic Welfare (SEW):** Quantifies the change in operational system costs (socio-economic welfare).
* **B2: Social costs of CO2 emissions:** Calculates the impact using societal cost assumptions (low, central, high).
* **B3: RES integration costs:** Tracks changes in renewable capacity, generation, and avoided curtailment.
* **B4: Non-direct greenhouse emissions:** Quantifies pollutants (NOx, SO2, PM, etc.) using fuel consumption multipliers.

## Configuration

CBA settings are defined in the `cba` section of the configuration file. You can refer to
the [configuration](configuration.md) page for a more comprehensive list of available PyPSA-Eur
and Open-TYNDP configuration options.

### Project Selection

* `planning_horizons`: Selects horizons (e.g., 2030, 2040).
* `projects`: Defines project identifiers (e.g., `t1-t35`).
* `cba_scenario_input`: If `use_presolved` is true, the workflow retrieves pre-solved SB networks from an archive.

!!! warning

    We recommend always running the CBA workflow with the latest pre-solved SB networks, which is what the
    default `data:open_tyndp_prelim:version: latest` selects. `cba_scenario_input:sb_version`
    overrides this version for CBA only, also per scenario. A pre-solved version may no longer match
    what a newer workflow expects, and nothing checks for that mismatch. From v0.10 onwards, the
    model follows the TYNDP 2026 cycle, so the CBA accepts only pre-solved networks from v0.10 onwards.
    Pre-v0.10 releases remain retrievable for the [`launch_presolved_explorer`](sb_rules.md#rule-launch_presolved_explorer) rule.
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

* `storage.cyclic_carriers`: Carriers that remain cyclic within each weekly window.
* `storage.soc_boundary_carriers`: Carriers pinned at window boundaries.
* `msv_extraction.resolution`: Controls temporal resolution for the MSV solve, with the same structure as `clustering.temporal` (e.g., `resolution: {averaging: 24h}`).

## Running Single vs Multiple Climate Years

Climate-year collections allow project benefits to be assessed across multiple weather years, consistent with the 2024 TYNDP implementation.

The CBA entry point `pixi run tyndp-cba` can run a **single scenario** that is one single climate year or a **collection scenario** that defines a list of child (climate years) scenarios under `cba.scenarios`.

Example Collection (`config/scenarios.tyndp.yaml`):

```yaml
NT-ws1995:
#  <<: *cba-common
  snapshots:
    start: "1995-01-01"
    end: "1996-01-01"

  cba:
    sb_scenario: NT


NT-ws2008:
#  <<: *cba-common
  snapshots:
    start: "2008-01-01"
    end: "2009-01-01"

  cba:
    sb_scenario: NT


NT-ws2009:
#  <<: *cba-common
  snapshots:
    start: "2009-01-01"
    end: "2010-01-01"

  cba:
    sb_scenario: NT

NT-wscenarios:
  cba:
    scenarios: [NT-ws2009, NT-ws2008, NT-ws1995]
```

Individual child scenarios (e.g., `NT-ws2009`) must define their specific `snapshots` and the `cba.sb_scenario` used as input.

!!! tip

    If too many parallel jobs cause out-of-memory issues, you can specify your machine's
    physical RAM limit in `profiles/default/config.yaml` for Snakemake to use
    when scheduling jobs:

    ```yaml
    resources:
      mem_mb: 16000
    ```

### Running Multiple Years

To run a collection like `NT-wscenarios`, modify `run.name` in `config/config.tyndp.yaml` or override it via command line:

```console
$ pixi run tyndp-cba --config run='{"name":"NT-wscenarios"}'
```

### Running a Single Climate Year

Similarly, a single climate year can be run by modifying `run.name` in `config/config.tyndp.yaml` to the desired scenario (e.g., `NT-ws2009`) or overriding it via command line:

```console
$ pixi run tyndp-cba --config run='{"name":"NT-ws2009"}'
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
