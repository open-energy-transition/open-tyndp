<!-- SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp> -->
<!-- SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur> -->
<!-- SPDX-License-Identifier: CC-BY-4.0 -->

# Open-TYNDP: Interfacing Open Energy System Planning with ENTSO-E Models and Contributing to TYNDP

![GitHub release (latest by date including pre-releases)](https://img.shields.io/github/v/release/open-energy-transition/open-tyndp?include_prereleases)
![commits behind PyPSA-Eur](https://img.shields.io/github/commits-difference/open-energy-transition/open-tyndp?base=master&head=PyPSA:pypsa-eur:master&label=commits%20behind%20PyPSA-Eur)
[![CI](https://github.com/open-energy-transition/open-tyndp/actions/workflows/test.yaml/badge.svg)](https://github.com/open-energy-transition/open-tyndp/actions)
[![Documentation](https://readthedocs.org/projects/open-tyndp/badge/?version=latest)](https://open-tyndp.readthedocs.io/en/latest/?badge=latest)
![GitHub repo size](https://img.shields.io/github/repo-size/open-energy-transition/open-tyndp)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.19372053.svg)](https://doi.org/10.5281/zenodo.19372053)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.3520874.svg)](https://doi.org/10.5281/zenodo.3520874)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.3938042.svg)](https://doi.org/10.5281/zenodo.3938042)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.14230568.svg)](https://doi.org/10.5281/zenodo.14230568)
[![Snakemake](https://img.shields.io/badge/snakemake-≥9.17-brightgreen.svg?style=flat)](https://snakemake.readthedocs.io)
[![Discord](https://img.shields.io/discord/911692131440148490?logo=discord)](https://discord.gg/AnuJBk23FU)
[![REUSE](https://api.reuse.software/badge/github.com/open-energy-transition/open-tyndp)](https://api.reuse.software/info/github.com/open-energy-transition/open-tyndp)


!!! warning
    Open-TYNDP is under active development and is not yet feature-complete. The current [development status](#development-status) and the general [limitations](limitations.md) are important to understand before using the model. Open-TYNDP now follows the TYNDP 2026 cycle, covering the National Trends+ (NT+) scenario and its High Economic Variant (HEV) and Low Economic Variant (LEV). The last release for the TYNDP 2024 cycle was [v0.9.2](https://github.com/open-energy-transition/open-tyndp/releases/tag/v0.9.2). Benchmarking against the TYNDP 2024 cycle is complete, and the outcomes can be viewed [online](https://open-tyndp.openenergytransition.org/). The GitHub repository's [issues](https://github.com/open-energy-transition/open-tyndp/issues) collect known topics we are working on (please feel free to help or make suggestions). The fact that this project relies on a soft-fork strategy implies that [upstream issues](https://github.com/PyPSA/PyPSA-Eur/issues) need to be addressed in the PyPSA-Eur repository. The [documentation](https://open-tyndp.readthedocs.io/) also remains a work in progress.


This repository introduces the open-source model of the Open-TYNDP research and innovation project, which is a collaboration between [Open Energy Transition (OET)](https://openenergytransition.org/) and the European Network of Transmission System Operators for Electricity (ENTSO-E).
The project's aim is to explore the capabilities of an open-source tool to replicate the Ten-Year Network Development Plan (TYNDP) 2026 by building a workflow based on [PyPSA-Eur](https://github.com/pypsa/pypsa-eur).
It seeks to complement the tools currently used in the TYNDP cycles, especially for Scenario Building (SB) and Cost-Benefit Analysis (CBA). This approach is designed to enhance transparency and lower barriers to stakeholder participation in European energy planning. Beyond Europe, the project aspires to demonstrate the viability of open-source (OS) frameworks in energy planning, encouraging broader global adoption.

To build trust in and ensure reproducibility with the new open-source toolchain, Open-TYNDP first replicated key figures from the TYNDP 2024 cycle and now aligns with the current TYNDP 2026 cycle. This process involves developing new features within the open-source domain to address existing gaps, integrating tools for data interoperability and dynamic visualizations, and publishing best practices to encourage the adoption of open energy models. Additionally, the project emphasizes stakeholder consultations and [interactive workshops](https://open-energy-transition.github.io/open-tyndp-workshops/intro.html) alongside the development of the open-source tool, further promoting collaboration and transparency throughout the process.

Benchmarking outcomes for the TYNDP 2024 NT scenario are presented [here](https://open-tyndp.openenergytransition.org/), while preliminary outcomes and outputs for every release can be found on [Zenodo](https://zenodo.org/records/18608105). To follow the project's development, subscribe to the [Open-TYNDP newsletter](https://openenergytransition.eo.page/opentyndp).

This repository is a soft-fork of [OET/PyPSA-Eur](https://github.com/open-energy-transition/pypsa-eur) and contains the entire project `Open-TYNDP` supported by OET, including code and documentation. The philosophy behind this repository is that no intermediary results are included, but all results are computed from raw data and code.

## Why Open-TYNDP?

- **Transparency** — Not only assumptions and inputs are visible and auditable, but the models themselves are fully open.
- **Reproducibility** — Any stakeholder is able to re-run the TYNDP 2026 National Trends+ scenario independently.
- **Additional Resource** — Facilitates broader expert contribution and peer review.
- **Automated Workflow** — The entire modelling process runs automatically from raw inputs to final outputs via [Snakemake](https://snakemake.readthedocs.io/) and [pixi](https://pixi.prefix.dev/).

## What Can You Do Now?

- **Independently reproduce** and examine the official TYNDP 2026 National Trends+ scenario.
- **Test custom scenarios** (e.g., alternative demand or RES assumptions) without starting from scratch.
- **Directly compare** open-source model results with ENTSO-E outputs in a transparent framework.
- **Collaborate** more easily across organizations using a shared, community-maintained codebase.
- **Scale globally** — Use the framework for regional data beyond Europe for transmission planning.

## Who Benefits from This?

- **TSO planners** — Faster iteration on grid investment scenarios and easier sensitivity analysis.
- **ENTSO-E leadership** — Credible, independent benchmarking builds process legitimacy.
- **Researchers & policymakers** — Full access to a pan-European model calibrated to official TYNDP 2026 data.
- **Grid planners beyond Europe** — A reusable framework for regional energy planning.

## Open-Source ecosystem

The Open-TYNDP repository builds on the open-source ecosystem of [PyPSA](https://github.com/pypsa/pypsa) and [PyPSA-Eur](https://github.com/pypsa/pypsa-eur), which are developed and maintained by several organizations, including [Open Energy Transition (OET)](https://openenergytransition.org/), [Technische Universität Berlin (TUB)](https://www.tu.berlin/en/ensys/), [Fraunhofer](https://www.fraunhofer.de/), [Ostbayerische Technische Hochschule (OTH)](https://www.oth-regensburg.de/en/), [Università di Pisa (UNIPI)](https://www.unipi.it/en/) and [Danmarks Tekniske Universitet (DTU)](https://www.dtu.dk/english/). This group of maintainers consists of individuals who have significantly contributed to the projects over time and earned the authority to review and accept change requests. This privilege comes with the responsibility to continuously work on the repository and contribute to enhancements, stability, security and more. This worldwide ecosystem involves energy researchers, system operators, regulators, NGOs, and policymakers.

![Open-Source Ecosystem](img/tyndp/open-source-ecosystem.png)

Within this ecosystem, independent organisations can develop their own private repositories using the publicly available Open-TYNDP and PyPSA-Eur codebases. This shared foundation ensures interoperability and creates opportunities for partnership through sharing and co-developing features. By using a soft-fork strategy, each private repository can benefit from the shared research and development environment and voluntarily contribute features. The shared foundation also enables organisations to request support and feature development from other actors.

Each organisation in this open-source ecosystem remains fully independent of the shared foundation, maintaining its own governance structure and decision-making processes regarding its codebase. Organisations are also free to keep parts of their code and sensitive data completely private.

Feel free to check out our explainer video on ["What is Open Energy Modelling"](https://youtu.be/YL3jibyEM9k), which covers key concepts such as "open source" and "open data". We also have a [video](https://youtu.be/Hh6Cnucq2FU) explaining the differences between frameworks, algebraic modelling languages, workflows and models, as well as how Open-TYNDP relates to PyPSA-Eur and PyPSA.

<div style="display: flex; gap: 1em; justify-content: center;">
<iframe width="340" height="191" src="https://www.youtube-nocookie.com/embed/YL3jibyEM9k?si=8cClRYVomnl-o0EY" title="YouTube video player" frameborder="0" allow="accelerometer; autoplay; clipboard-write; encrypted-media; gyroscope; picture-in-picture; web-share" referrerpolicy="strict-origin-when-cross-origin" allowfullscreen></iframe>
<iframe width="340" height="191" src="https://www.youtube-nocookie.com/embed/Hh6Cnucq2FU?si=CC7mG2zYH-AUJDld" title="YouTube video player" frameborder="0" allow="accelerometer; autoplay; clipboard-write; encrypted-media; gyroscope; picture-in-picture; web-share" referrerpolicy="strict-origin-when-cross-origin" allowfullscreen></iframe>
</div>



## Development status {#development-status}

!!! warning
    Open-TYNDP is under active development and is not yet feature-complete. The current [development status](#development-status) and the general [limitations](limitations.md) are important to understand before using the model. Open-TYNDP now follows the TYNDP 2026 cycle, covering the National Trends+ (NT+) scenario and its High Economic Variant (HEV) and Low Economic Variant (LEV). The last release for the TYNDP 2024 cycle was [v0.9.2](https://github.com/open-energy-transition/open-tyndp/releases/tag/v0.9.2). Benchmarking against the TYNDP 2024 cycle is complete, and the outcomes can be viewed [online](https://open-tyndp.openenergytransition.org/). The GitHub repository's [issues](https://github.com/open-energy-transition/open-tyndp/issues) collect known topics we are working on (please feel free to help or make suggestions). The fact that this project relies on a soft-fork strategy implies that [upstream issues](https://github.com/PyPSA/PyPSA-Eur/issues) need to be addressed in the PyPSA-Eur repository. The [documentation](https://open-tyndp.readthedocs.io/) also remains a work in progress.

### Already implemented features

The major features already implemented are summarized below. Please refer to the [release notes](release_notes.md) for a more comprehensive list of features and to the [pull requests](https://github.com/open-energy-transition/open-tyndp/pulls?q=is%3Apr+state%3Aclosed) for extensive documentation of the implementations.

#### TYNDP 2026 cycle

The alignment with the TYNDP 2026 cycle follows the [TYNDP 2026 Scenarios Methodology Report](https://2026.entsos-tyndp-scenarios.eu/scenarios-methodology-report/). It builds on the features of the TYNDP 2024 cycle listed in its [dedicated page](tyndp_docs_2024.md).

- Added the retrieval of the TYNDP 2026 data package as a separate, versioned dataset (see PRs [#816](https://github.com/open-energy-transition/open-tyndp/pull/816), [#893](https://github.com/open-energy-transition/open-tyndp/pull/893), [#1055](https://github.com/open-energy-transition/open-tyndp/pull/1055), [#1148](https://github.com/open-energy-transition/open-tyndp/pull/1148)).
- Introduced the NT+ scenario with its HEV and LEV variants, as well as removed the DE and GA scenarios (see PRs [#1066](https://github.com/open-energy-transition/open-tyndp/pull/1066), [#1092](https://github.com/open-energy-transition/open-tyndp/pull/1092)).
- Aligned the electricity and hydrogen topologies, including the hydrogen import corridors, with the TYNDP 2026 reference grids (see PRs [#920](https://github.com/open-energy-transition/open-tyndp/pull/920), [#939](https://github.com/open-energy-transition/open-tyndp/pull/939)).
- Added PECD v4.2 renewable profiles and hydro inflows (see PRs [#843](https://github.com/open-energy-transition/open-tyndp/pull/843), [#887](https://github.com/open-energy-transition/open-tyndp/pull/887), [#1059](https://github.com/open-energy-transition/open-tyndp/pull/1059)).
- Aligned the PEMMDB generation capacities and profiles, including Shared RES (SRES) and Dedicated RES (DRES) generation (see PRs [#865](https://github.com/open-energy-transition/open-tyndp/pull/865), [#999](https://github.com/open-energy-transition/open-tyndp/pull/999), [#1083](https://github.com/open-energy-transition/open-tyndp/pull/1083), [#1130](https://github.com/open-energy-transition/open-tyndp/pull/1130)).
- Added the TYNDP 2026 demands (with market, prosumer and behind-the-meter electricity demands) and the prosumer modelling with wheeling charges (see PRs [#808](https://github.com/open-energy-transition/open-tyndp/pull/808), [#944](https://github.com/open-energy-transition/open-tyndp/pull/944), [#935](https://github.com/open-energy-transition/open-tyndp/pull/935)).
- Added explicit passenger EV fleets with smart charging and V2G (see PR [#1039](https://github.com/open-energy-transition/open-tyndp/pull/1039)).
- Added hybrid heat pumps with CH4 and H2 boilers (see PR [#1090](https://github.com/open-energy-transition/open-tyndp/pull/1090)).
- Added the synthetic fuels methodology with domestic production and imports of e-liquids and SNG (see PR [#1098](https://github.com/open-energy-transition/open-tyndp/pull/1098)).
- Aligned the H2 storage, SMR, battery and nuclear assumptions (see PRs [#931](https://github.com/open-energy-transition/open-tyndp/pull/931), [#892](https://github.com/open-energy-transition/open-tyndp/pull/892), [#1073](https://github.com/open-energy-transition/open-tyndp/pull/1073)).
- Aligned the technology assumptions, CO2 prices and Supply Tool values (see PRs [#880](https://github.com/open-energy-transition/open-tyndp/pull/880), [#1038](https://github.com/open-energy-transition/open-tyndp/pull/1038), [#941](https://github.com/open-energy-transition/open-tyndp/pull/941), [#1041](https://github.com/open-energy-transition/open-tyndp/pull/1041)).
- Aligned the Scenario Building benchmarking with the TYNDP 2026 Time Series Dashboards and Scenarios Report (see PR [#960](https://github.com/open-energy-transition/open-tyndp/pull/960)).

If you used Open-TYNDP for the TYNDP 2024 cycle, the [Open-TYNDP cycle migration guide](migration_tyndp_2026.md) explains what changed between Open-TYNDP 2024 and Open-TYNDP 2026.

The features, topologies and results of the TYNDP 2024 cycle are documented on the [TYNDP 2024 cycle](tyndp_docs_2024.md) page.

### Features in development

While multiple TYNDP features have already been introduced into the Open-TYNDP model, several other features and assumptions are still in development and currently rely on default implementations and assumptions from PyPSA-Eur.

| **Milestone** | **Feature** | **PR**                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                | **Status** |
|---|---|-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|---|
| **Visualizations and workflow automation** | Automated workflow |                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                       | ✅ |
| | TYNDP plotting routines | [#443](https://github.com/open-energy-transition/open-tyndp/pull/443), [#669](https://github.com/open-energy-transition/open-tyndp/pull/669), [#724](https://github.com/open-energy-transition/open-tyndp/pull/724)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                          | 🔨 |
| **Automated tests and benchmarks** | Automated benchmarking routine | [#73](https://github.com/open-energy-transition/open-tyndp/pull/73), [#117](https://github.com/open-energy-transition/open-tyndp/pull/117), [#281](https://github.com/open-energy-transition/open-tyndp/pull/281), [#467](https://github.com/open-energy-transition/open-tyndp/pull/467), [#543](https://github.com/open-energy-transition/open-tyndp/pull/543), [#574](https://github.com/open-energy-transition/open-tyndp/pull/574), [#607](https://github.com/open-energy-transition/open-tyndp/pull/607), [#615](https://github.com/open-energy-transition/open-tyndp/pull/615), [#609](https://github.com/open-energy-transition/open-tyndp/pull/609), [#604](https://github.com/open-energy-transition/open-tyndp/pull/604), [#667](https://github.com/open-energy-transition/open-tyndp/pull/667), [#663](https://github.com/open-energy-transition/open-tyndp/pull/663), [#657](https://github.com/open-energy-transition/open-tyndp/pull/657), [#680](https://github.com/open-energy-transition/open-tyndp/pull/680), [#718](https://github.com/open-energy-transition/open-tyndp/pull/718), [#960](https://github.com/open-energy-transition/open-tyndp/pull/960) | ✅ |
| **TYNDP modelling features** | Perfect foresight optimization |                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                       | ⌛ |
| | Security of Supply (SoS) loop |                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                       | ⌛ |
| **Existing infrastructure and associated parameters** | Electricity reference grid | [#18](https://github.com/open-energy-transition/open-tyndp/pull/18), [#340](https://github.com/open-energy-transition/open-tyndp/pull/340), [#489](https://github.com/open-energy-transition/open-tyndp/pull/489), [#496](https://github.com/open-energy-transition/open-tyndp/pull/496), [#527](https://github.com/open-energy-transition/open-tyndp/pull/527), [#920](https://github.com/open-energy-transition/open-tyndp/pull/920) | ✅ |
| | Hydrogen reference grid | [#17](https://github.com/open-energy-transition/open-tyndp/pull/17), [#36](https://github.com/open-energy-transition/open-tyndp/pull/36), [#475](https://github.com/open-energy-transition/open-tyndp/pull/475), [#537](https://github.com/open-energy-transition/open-tyndp/pull/537), [#611](https://github.com/open-energy-transition/open-tyndp/pull/611), [#920](https://github.com/open-energy-transition/open-tyndp/pull/920) | ✅ |
| | Offshore grid | [#54](https://github.com/open-energy-transition/open-tyndp/pull/54), [#654](https://github.com/open-energy-transition/open-tyndp/pull/654), [#656](https://github.com/open-energy-transition/open-tyndp/pull/656)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                     | ✅ |
| | PECD data | [#53](https://github.com/open-energy-transition/open-tyndp/pull/53), [#71](https://github.com/open-energy-transition/open-tyndp/pull/71), [#473](https://github.com/open-energy-transition/open-tyndp/pull/473), [#843](https://github.com/open-energy-transition/open-tyndp/pull/843), [#887](https://github.com/open-energy-transition/open-tyndp/pull/887) | ✅ |
| | Hydro inflows | [#77](https://github.com/open-energy-transition/open-tyndp/pull/77), [#338](https://github.com/open-energy-transition/open-tyndp/pull/338), [#1059](https://github.com/open-energy-transition/open-tyndp/pull/1059) | ✅ |
| | PEMMDB capacities & must-runs processing | [#97](https://github.com/open-energy-transition/open-tyndp/pull/97), [#865](https://github.com/open-energy-transition/open-tyndp/pull/865), [#1083](https://github.com/open-energy-transition/open-tyndp/pull/1083), [#1130](https://github.com/open-energy-transition/open-tyndp/pull/1130) | ✅ |
| | Cost assumptions and Supply Tool values | [#880](https://github.com/open-energy-transition/open-tyndp/pull/880), [#941](https://github.com/open-energy-transition/open-tyndp/pull/941), [#1038](https://github.com/open-energy-transition/open-tyndp/pull/1038), [#1041](https://github.com/open-energy-transition/open-tyndp/pull/1041) | ✅ |
| **TYNDP demand** | Electricity | [#14](https://github.com/open-energy-transition/open-tyndp/pull/14), [#808](https://github.com/open-energy-transition/open-tyndp/pull/808), [#944](https://github.com/open-energy-transition/open-tyndp/pull/944) | ✅ |
| | Hydrogen | [#169](https://github.com/open-energy-transition/open-tyndp/pull/169), [#230](https://github.com/open-energy-transition/open-tyndp/pull/230), [#531](https://github.com/open-energy-transition/open-tyndp/pull/531)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                   | ✅ |
| | Methane | [#208](https://github.com/open-energy-transition/open-tyndp/pull/208), [#220](https://github.com/open-energy-transition/open-tyndp/pull/220), [#1090](https://github.com/open-energy-transition/open-tyndp/pull/1090)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                          | ✅ |
| | Synthetic fuels | [#1098](https://github.com/open-energy-transition/open-tyndp/pull/1098) | ✅ |
| | District heating |                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                       | ⌛ |
| | Energy imports | [#939](https://github.com/open-energy-transition/open-tyndp/pull/939), [#1098](https://github.com/open-energy-transition/open-tyndp/pull/1098) | ✅ |
| **TYNDP technologies and carriers** | TYNDP generation technologies (incl. SRES and DRES) | [#115](https://github.com/open-energy-transition/open-tyndp/pull/115), [#139](https://github.com/open-energy-transition/open-tyndp/pull/139), [#195](https://github.com/open-energy-transition/open-tyndp/pull/195), [#248](https://github.com/open-energy-transition/open-tyndp/pull/248), [#338](https://github.com/open-energy-transition/open-tyndp/pull/338), [#447](https://github.com/open-energy-transition/open-tyndp/pull/447), [#494](https://github.com/open-energy-transition/open-tyndp/pull/494), [#505](https://github.com/open-energy-transition/open-tyndp/pull/505), [#490](https://github.com/open-energy-transition/open-tyndp/pull/490), [#521](https://github.com/open-energy-transition/open-tyndp/pull/521), [#535](https://github.com/open-energy-transition/open-tyndp/pull/535), [#564](https://github.com/open-energy-transition/open-tyndp/pull/564), [#552](https://github.com/open-energy-transition/open-tyndp/pull/552), [#541](https://github.com/open-energy-transition/open-tyndp/pull/541), [#253](https://github.com/open-energy-transition/open-tyndp/pull/253), [#598](https://github.com/open-energy-transition/open-tyndp/pull/598), [#547](https://github.com/open-energy-transition/open-tyndp/pull/547), [#831](https://github.com/open-energy-transition/open-tyndp/pull/831), [#892](https://github.com/open-energy-transition/open-tyndp/pull/892), [#931](https://github.com/open-energy-transition/open-tyndp/pull/931), [#999](https://github.com/open-energy-transition/open-tyndp/pull/999), [#1073](https://github.com/open-energy-transition/open-tyndp/pull/1073) |🔨 |
| | Prosumer modelling | [#935](https://github.com/open-energy-transition/open-tyndp/pull/935) | ✅ |
| | EV modelling | [#1039](https://github.com/open-energy-transition/open-tyndp/pull/1039)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                               | ✅ |
| | Synthetic fuel carriers | [#1098](https://github.com/open-energy-transition/open-tyndp/pull/1098) | ✅ |
| | Hybrid heat pumps | [#1090](https://github.com/open-energy-transition/open-tyndp/pull/1090)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                               | ✅ |
| | Industrial electricity and hydrogen demands |                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                       | ⌛ |
| | Hydrogen zones | [#17](https://github.com/open-energy-transition/open-tyndp/pull/17)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                   | ✅ |
| **CBA Assessment Framework** | TOOT/PINT methodology | [#149](https://github.com/open-energy-transition/open-tyndp/pull/149), [#211](https://github.com/open-energy-transition/open-tyndp/pull/211), [#199](https://github.com/open-energy-transition/open-tyndp/pull/199), [#217](https://github.com/open-energy-transition/open-tyndp/pull/217), [#385](https://github.com/open-energy-transition/open-tyndp/pull/385), [#353](https://github.com/open-energy-transition/open-tyndp/pull/353), [#426](https://github.com/open-energy-transition/open-tyndp/pull/426), [#441](https://github.com/open-energy-transition/open-tyndp/pull/441), [#719](https://github.com/open-energy-transition/open-tyndp/pull/719), [#790](https://github.com/open-energy-transition/open-tyndp/pull/790), [#802](https://github.com/open-energy-transition/open-tyndp/pull/802), [#838](https://github.com/open-energy-transition/open-tyndp/pull/838), [#897](https://github.com/open-energy-transition/open-tyndp/pull/897)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         | ✅ |
| | Climate years (weighted average) | [#529](https://github.com/open-energy-transition/open-tyndp/pull/529)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                 | 🔨 |
| **CBA Benchmarking** | | [#405](https://github.com/open-energy-transition/open-tyndp/pull/405), [#753](https://github.com/open-energy-transition/open-tyndp/pull/753)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                          | ✅ |
| **CBA Benefit Indicators** | B1: Socioeconomic Welfare (SEW) | [#186](https://github.com/open-energy-transition/open-tyndp/pull/186), [#523](https://github.com/open-energy-transition/open-tyndp/pull/523), [#578](https://github.com/open-energy-transition/open-tyndp/pull/578), [#668](https://github.com/open-energy-transition/open-tyndp/pull/668)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                            | ✅ |
| | B2: CO₂ Variation with societal costs | [#348](https://github.com/open-energy-transition/open-tyndp/pull/348), [#709](https://github.com/open-energy-transition/open-tyndp/pull/709)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                          | ✅ |
| | B3: DRES Integration (curtailment reduction) | [#350](https://github.com/open-energy-transition/open-tyndp/pull/350)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                 | ✅ |
| | B4: Non-CO₂ Emissions (NOx, SOx, PM2.5/10, NMVOC, NH₃) | [#398](https://github.com/open-energy-transition/open-tyndp/pull/398), [#709](https://github.com/open-energy-transition/open-tyndp/pull/709)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                          | ✅ |
| | B5: Grid Losses, B6: Adequacy, B7: Flexibility, B8: Stability, B9: Reserves reduction | n/a                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                   | |

!!! note "See also"
    See also the [GitHub repository issues](https://github.com/open-energy-transition/open-tyndp/issues) for a comprehensive list of currently open issues.


## Citing Open-TYNDP

If you want to cite a specific Open-TYNDP version, since v0.6, each release is archived on Zenodo with a release-specific DOI:

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.19372053.svg)](https://doi.org/10.5281/zenodo.19372053)


Versions v0.5 and v0.5.1 are archived at [10.5281/zenodo.18494362](https://doi.org/10.5281/zenodo.18494362). Earlier releases are not archived.

If you use Open-TYNDP in your research, please cite it as shown on Zenodo or using the "Cite this repository" button in the sidebar of [Open-TYNDP](https://github.com/open-energy-transition/open-tyndp).

This work builds upon [PyPSA-Eur](https://github.com/pypsa/pypsa-eur) and follows the methodology described in [ENTSO-E's and ENTSOG's TYNDP 2026 Scenarios Methodology Report](https://2026.entsos-tyndp-scenarios.eu/scenarios-methodology-report/).


## Background on PyPSA-Eur

### Electricity System

The electricity system representation contains alternating current lines at
and above 220 kV voltage level and all high voltage direct current lines,
substations, an open database of conventional power plants, time series for
electrical demand and variable renewable generator availability, geographic
potentials for the expansion of wind and solar power.

The model is suitable both for operational studies and generation and
transmission expansion planning studies. The continental scope and highly
resolved spatial scale enables a proper description of the long-range smoothing
effects for renewable power generation and their varying resource availability.

![](img/base.png){width=70%}

### Sector-Coupled Energy System

A sector-coupled extension adds demand and supply for the following sectors:
transport, space and water heating, biomass, energy consumption in the
agriculture, industry and industrial feedstocks, carbon management, carbon
capture and usage/sequestration. This completes the energy system and includes
all greenhouse gas emitters except waste management, agriculture, forestry and
land use. The diagram below gives an overview of the sectors and the links
between them:

!!! note
    This extension replaces the functionality that previously shipped under the **PyPSA-Eur-Sec** name.

![](img/multisector_figure.png){width=70%}

!!! note
    You can find showcases of the model's capabilities in the Supplementary Materials of the
    Joule paper [The potential role of a hydrogen network in Europe](https://doi.org/10.1016/j.joule.2023.06.016), the Supplementary Materials of another [paper in Joule with a
    description of the industry sector](https://doi.org/10.1016/j.joule.2022.04.016), or in [a 2021 presentation
    at EMP-E](https://nworbmot.org/energy/brown-empe.pdf).
    The sector-coupled extension of PyPSA-Eur was
    initially described in the paper [Synergies of sector coupling and transmission
    reinforcement in a cost-optimised, highly renewable European energy system](https://arxiv.org/abs/1801.05290) (2018) but it differs by being based on the
    higher resolution electricity transmission model [PyPSA-Eur](https://github.com/PyPSA/pypsa-eur) rather than a one-node-per-country model,
    and by including biomass, industry, industrial feedstocks, aviation, shipping,
    better carbon management, carbon capture and usage/sequestration, and gas
    networks.

### About

PyPSA-Eur is designed to be imported into the open energy system modelling
framework [PyPSA](https://www.pypsa.org) for which [documentation](https://pypsa.readthedocs.io) is available as well. However, since the
workflow is modular, it should be easy to adapt the data workflow to other
modelling frameworks.

The restriction to freely available and open data encourages the open exchange
of model data developments and eases the comparison of model results. It
provides a full, automated software pipeline to assemble the load-flow-ready
model from the original datasets, which enables easy replacement and improvement
of the individual parts.

!!! warning
    PyPSA-Eur is under active development and has several
    [limitations](limitations.md) which
    you should understand before using the model. The GitHub repository
    [issues](https://github.com/PyPSA/pypsa-eur/issues) collect known
    topics we are working on. Please feel free to help or make suggestions.

This project is currently maintained by the [Department of Digital
Transformation in Energy Systems](https://www.tu.berlin/en/ensys) at the
[Technische Universität Berlin](https://www.tu.berlin). Previous versions were
developed within the [IAI](http://www.iai.kit.edu) at the [Karlsruhe Institute
of Technology (KIT)](http://www.kit.edu/english/index.php) which was funded by
the [Helmholtz Association](https://www.helmholtz.de/en/), and by the
[Renewable Energy Group](https://web.archive.org/web/20250425151540/https://www.fias.science/en/theoretical-sciences/research-groups/stefan-schramm/)
at [FIAS](https://fias.uni-frankfurt.de/) to carry out simulations for the
[CoNDyNet project](http://condynet.de/), financed by the [German Federal
Ministry for Education and Research (BMBF)](https://www.bmbf.de/en/index.html)
as part of the [Stromnetze Research Initiative](http://forschung-stromnetze.info/projekte/grundlagen-und-konzepte-fuer-effiziente-dezentrale-stromnetze/).

### Workflow

[![Workflow](img/workflow.svg)](img/workflow.svg)

!!! note
    The graph above was generated using
    `pixi run snakemake --rulegraph dot --forceall | sed -n "/digraph/,/}/p" | pixi run dot -Tsvg -o doc/img/workflow.svg`

The rule set follows `base → simplified → clustered → composed → solved`.
Intermediate networks (`networks/simplified.nc`, `networks/clustered.nc`,
`networks/composed_{horizon}.nc`) are stored in `resources/{run}`, while solved
networks are always written to `results/{run}/networks/solved_{horizon}.nc`.

### Learning Energy System Modelling

If you are (relatively) new to energy system modelling and optimisation and plan
to use PyPSA-Eur, the following resources are one way to get started in addition
to reading this documentation.

- Documentation of [PyPSA](https://pypsa.readthedocs.io), the package for
  modelling energy systems which PyPSA-Eur uses under the hood.
- Course on [Energy Systems](https://nworbmot.org/courses/es-22/) given at
  Technical University of Berlin by [Prof. Dr. Tom Brown](https://nworbmot.org).
- Course on [Data Science for Energy System Modelling](https://fneum.github.io/data-science-for-esm/)
  given at Technical University of Berlin by [Dr. Fabian Neumann](https://fneum.org/).

### Citing PyPSA-Eur

If you use PyPSA-Eur for your research, we would appreciate it if you would cite one of the following papers:

For electricity-only studies:

```bibtex
@article{PyPSAEur,
    author = "Jonas Hoersch and Fabian Hofmann and David Schlachtberger and Tom Brown",
    title = "PyPSA-Eur: An open optimisation model of the European transmission system",
    journal = "Energy Strategy Reviews",
    volume = "22",
    pages = "207--215",
    year = "2018",
    doi = "10.1016/j.esr.2018.08.012",
    eprint = "1806.01613"
}
```

For sector-coupling studies:

```bibtex
@misc{PyPSAEurSec,
    author = "Fabian Neumann and Elisabeth Zeyen and Marta Victoria and Tom Brown",
    title = "The potential role of a hydrogen network in Europe",
    journal = "Joule",
    volume = "7",
    pages = "1--25",
    year = "2023",
    eprint = "2207.05816",
    doi = "10.1016/j.joule.2023.06.016",
}
```

For sector-coupling studies with pathway optimisation:

```bibtex
@article{SpeedTechnological2022,
    title = "Speed of technological transformations required in {Europe} to achieve different climate goals",
    author = "Marta Victoria and Elisabeth Zeyen and Tom Brown",
    journal = "Joule",
    volume = "6",
    number = "5",
    pages = "1066--1086",
    year = "2022",
    doi = "10.1016/j.joule.2022.04.016",
    eprint = "2109.09563",
}
```

If you want to cite a specific PyPSA-Eur version, each release of PyPSA-Eur is stored on Zenodo with a release-specific DOI:

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.3520874.svg)](https://doi.org/10.5281/zenodo.3520874)

### Operating Systems

The PyPSA-Eur workflow is continuously tested for Linux, macOS and Windows (WSL only).

