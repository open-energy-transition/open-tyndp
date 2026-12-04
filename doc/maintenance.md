<!-- SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp> -->
<!-- SPDX-License-Identifier: CC-BY-4.0 -->

# Maintenance

This guide summarises routine maintenance practices for Open-TYNDP. It complements the [contributing guide](contributing.md), the [fork migration guide](migration.md#fork-migration) and the [validation development guide](validation_dev.md). It is not a complete command-level runbook for upstream synchronization: the available repository evidence does not establish one.

## Purpose and scope

This page is for maintainers and regular contributors who need to:

- understand how Open-TYNDP relates to its upstream projects;
- synchronise upstream changes without losing project-specific work;
- apply the repository's branching, review, linting, documentation and testing practices;
- prepare a contribution that follows the release-note and four-eyes requirements.

It does not define the modelling methodology, configuration schema or upstream project policies. For those, follow the linked project documentation.

## Project ecosystem

Open-TYNDP is a soft-fork of [OET/PyPSA-Eur](https://github.com/open-energy-transition/pypsa-eur). OET/PyPSA-Eur is itself a soft-fork of [PyPSA/PyPSA-Eur](https://github.com/PyPSA/PyPSA-Eur). Open-TYNDP therefore maintains its own project-specific changes while tracking the OET fork, and the OET fork tracks the open-source PyPSA-Eur project.

| Resource | Role |
| --- | --- |
| [Open-TYNDP repository](https://github.com/open-energy-transition/open-tyndp) | Main project repository and issue tracker. |
| [Open-TYNDP documentation](https://open-tyndp.readthedocs.io/) | Published project documentation. |
| [OET/PyPSA-Eur](https://github.com/open-energy-transition/pypsa-eur) | Direct upstream for the Open-TYNDP synchronization work described in this guide. |
| [OET SoftForkStrategy](https://open-energy-transition.github.io/handbook/docs/Engineering/SoftForkStrategy) | General OET guidance for maintaining soft-forks. |
| [PyPSA/PyPSA-Eur](https://github.com/PyPSA/PyPSA-Eur) | Open-source upstream of the OET fork. |
| [TYNDP 2026 data](tyndp_2026.md) | Project-specific data documentation and versioning. |
| [Migration guide](migration.md#fork-migration) | Guidance for maintaining a fork through upstream workflow changes. |

In this guide, **upstream** means `open-energy-transition/pypsa-eur`, because that is the repository used by the audited Open-TYNDP synchronization PRs. The OET SoftForkStrategy uses "upstream" for the open-source PyPSA repositories instead. Keep this distinction in mind when reading OET-wide guidance.

## Upstream synchronization

### What is verified

The following practices are verified by Open-TYNDP PRs [#994](https://github.com/open-energy-transition/open-tyndp/pull/994) and [#1082](https://github.com/open-energy-transition/open-tyndp/pull/1082):

1. Upstream synchronization changes came from `open-energy-transition/pypsa-eur`.
2. Dedicated synchronization branches targeted `master`.
3. Compatibility work was handled in separate stacked PRs.
4. Compatibility PRs were squash-merged into the synchronization branches.
5. Synchronization PRs were merged into `master` using merge commits.
6. Maintainers explicitly instructed that synchronization PRs must not be squash-merged.
7. CI validation was performed for both PRs. PR #994 also documents a high-resolution validation run; the available evidence does not establish one for PR #1082.

PR #994 synchronized OET/PyPSA-Eur at commit `262454edc3d69564b603b9bb4c194499c1d8e02a` and explicitly excluded the PyPSA-Eur workflow-streamlining refactor. Compatibility fixes were handled in [#947](https://github.com/open-energy-transition/open-tyndp/pull/947). PR #1082 then brought in the workflow streamlining and further OET/PyPSA-Eur changes, with compatibility fixes in [#1084](https://github.com/open-energy-transition/open-tyndp/pull/1084). This shows that upstream changes may arrive in stages and that a later synchronization can include work deliberately left out of an earlier one.

### Sequence observed in recent synchronization PRs

The audited PRs show this sequence:

1. Create a dedicated synchronization branch from `master`.
2. Merge the selected upstream changes into that branch and resolve conflicts there.
3. If additional work is needed to make Open-TYNDP compatible, open a separate stacked PR on top of the synchronization branch.
4. Squash-merge the stacked compatibility PR into the synchronization branch.
5. Run CI and, when requested by maintainers, high-resolution validation.
6. Merge the synchronization PR into `master` with a merge commit. Do not squash it.
7. Follow the current release-note requirement in the [contributing guide](contributing.md#release-notes) and [pull request template](https://github.com/open-energy-transition/open-tyndp/blob/master/.github/pull_request_template.md), and link the related synchronization and compatibility PRs. In the audited history, PR #1082 included a release-note entry while PR #994 did not.

The exact synchronization branch names used in #994 and #1082 are historical examples, not a documented naming rule. The release-note requirement comes from the current contribution guidelines, not from a consistent pattern across past synchronization PRs.

### What repository evidence does not establish

!!! warning "Not established by repository evidence"
    The available Open-TYNDP PRs reference remote and branch names such as `PyPSA:master` and `upstream/master`, but they do not establish a canonical remote/ref policy, fetch or merge commands, synchronization frequency, or a mandatory high-resolution/HPC validation requirement. They also do not establish whether Open-TYNDP should merge directly from PyPSA/PyPSA-Eur, or whether every synchronization must use a stacked compatibility PR. Treat the names and procedures seen in those PRs as historical examples, not an officially documented synchronization procedure. Do not present these details as Open-TYNDP policy without maintainer confirmation.

The OET SoftForkStrategy provides general soft-fork guidance and contains Git commands for contributing OET changes to the open-source upstream and for maintaining a long-living project branch. Those commands are not established Open-TYNDP synchronization commands. When in doubt, ask the maintainers to confirm the intended remote, ref, validation scope and merge procedure before writing a prescriptive runbook.

## Git branching and merge practices

- Contributions to the current TYNDP 2026 cycle target `master`. The `tyndp-2024` branch only receives critical fixes.
- All contributions follow the four-eyes principle: a second person reviews changes before they are incorporated, including changes made by maintainers.
- Synchronization work uses a dedicated branch and a pull request targeting `master`.
- Synchronization PRs are merged with merge commits. Maintainers have explicitly stated that they must not be squash-merged.
- In the audited PRs #994 and #1082, compatibility work was kept in a separate stacked PR and squash-merged into the synchronization branch before the synchronization PR was merged. This does not establish that every synchronization must use a stacked compatibility PR.
- OET soft-fork guidance recommends squash-merging feature PRs into the fork's main branch. Open-TYNDP does not currently document a separate mandatory feature-PR merge method beyond the review requirements in the [contributing guide](contributing.md).

## Code quality and linting

The project uses [pre-commit](https://pre-commit.com/index.html) to run formatting, linting and repository checks. Install [pixi](https://pixi.sh/latest/) first, then run:

```bash
pixi run -e dev pre-commit install
pixi run -e dev pre-commit run --all
```

Running pre-commit locally helps catch formatting, linting, licence and secret-detection issues before you open a pull request. Opening a pull request triggers CI, which runs the configured checks; do not assume that CI will apply fixes automatically.

The main hooks cover:

| Hook area | Purpose |
| --- | --- |
| Ruff | Lint and format Python code. |
| codespell | Find common spelling mistakes in Python, Markdown and reStructuredText files. |
| pretty-format-yaml | Format YAML files consistently. |
| snakefmt | Format Snakemake rule and workflow files. |
| reuse-lint-file | Check REUSE/SPDX licence metadata. New files need an SPDX header. |
| gitleaks | Detect committed secrets. |
| check-jsonschema | Validate `.zenodo.json` against its schema. |
| jupyter-notebook-cleanup | Remove notebook output and kernel metadata. |

CI also runs a focused pylint check for undefined names in the main workflow scripts:

```bash
pixi run -e dev pylint --disable=all --enable=E0601,E0606 --output-format=parseable scripts/add_* scripts/prepare_* scripts/solve_*
```

## Documentation maintenance

Documentation pages live under `doc/` and are built with MkDocs. The navigation in `mkdocs.yml` is explicit, so a new page must be added to the appropriate section before it can be reached in the published documentation.

Build the documentation from the project root with:

```bash
pixi run build-docs site
```

Preview the site locally with:

```bash
pixi run -e doc mkdocs serve
```

The generated HTML can be reviewed under `site/html/`. External links are checked by the link-check workflow using the repository's `.lychee.toml` configuration.

When adding or editing documentation:

- keep the page in the correct navigation section;
- use the project's Markdown conventions and relative links for local pages;
- add an SPDX header to new documentation files;
- update the relevant existing page instead of duplicating content;
- add a release-note entry for user-visible documentation changes;
- update validation documentation when configuration behaviour changes, following the [validation development guide](validation_dev.md).

## Testing and validation

Use the Pixi tasks defined in `pixi.toml` to run the relevant checks locally.

| Check | Command |
| --- | --- |
| Unit tests | `pixi run -e open-tyndp unit-tests` |
| Integration workflow checks (test configs) | `pixi run -e open-tyndp integration-tests` |
| Streamlined integration tests | `pixi run -e open-tyndp integration-tests-streamlined` |
| Scenario Building smoke test | `pixi run -e open-tyndp tyndp-sb-test` |
| Cost-Benefit Analysis smoke test | `pixi run -e open-tyndp tyndp-cba-test` |
| Weather-scenario test | `pixi run -e open-tyndp tyndp-wscenarios-test` |
| Configuration validation | `pixi run -e open-tyndp validate-config config/config.tyndp.yaml` |
| Regenerate configuration files | `pixi run -e open-tyndp generate-config` |
| Combined SB/CBA/integration/unit tests | `pixi run -e open-tyndp all-tests` |

For `validate-config`, pass one or more configuration paths after the task name; the task forwards them to pytest's `--validate-config` option.

CI runs the unit, integration, SB and CBA test workflows. Configuration schema checks run within the unit-test suite (`pytest test`), not as a separate workflow. A documentation-only change normally needs the documentation build and link checks rather than the full model test suite.

PR #994 documents a high-resolution validation run; the available evidence does not establish one for PR #1082. The repository evidence does not make high-resolution validation mandatory for every synchronization. Maintainers should confirm the required validation scope for each synchronization.

## Release notes and contribution practices

The [contributing guide](contributing.md#release-notes) and [pull request template](https://github.com/open-energy-transition/open-tyndp/blob/master/.github/pull_request_template.md) ask every pull request to add a bullet to the upcoming release section at the top of `doc/release_notes.md`. State what changed for the user in one or two sentences, start bugfixes with `Bugfix:`, and refer to rules with the `[rule_name][]` syntax. The bullets are sorted into features, changes and bugfixes at release time.

For contributions:

- follow the four-eyes review principle;
- use the repository's [pull request template](https://github.com/open-energy-transition/open-tyndp/blob/master/.github/pull_request_template.md);
- complete the required checklist items, including testing and the release-note entry;
- follow the [AI-based contribution policy](contributing.md#ai-based-contributions);
- link related issues and pull requests;
- use the [fork migration guide](migration.md#fork-migration) when adapting a fork to upstream workflow changes.

## Quick-reference checklists

### Documentation change

- [ ] Add or update the page under `doc/`.
- [ ] Add the page to `mkdocs.yml` if it is new.
- [ ] Add the SPDX header to new files.
- [ ] Run `pixi run build-docs site`.
- [ ] Check local and external links.
- [ ] Add a release-note entry.
- [ ] Request a second-person review.

### Code or configuration change

- [ ] Run `pixi run -e dev pre-commit run --all`.
- [ ] Run `pixi run -e open-tyndp unit-tests`.
- [ ] Run the relevant integration, SB or CBA task.
- [ ] Validate configuration changes with `pixi run -e open-tyndp validate-config config/config.tyndp.yaml` or another configuration path.
- [ ] Regenerate configuration files with `pixi run -e open-tyndp generate-config` when needed.
- [ ] Add a release-note entry.
- [ ] Request a second-person review.

### Upstream synchronization

- [ ] Confirm the intended upstream source and synchronization scope with maintainers.
- [ ] Create a dedicated synchronization branch targeting `master`.
- [ ] Resolve conflicts on the synchronization branch.
- [ ] Open a separate stacked compatibility PR if compatibility changes are needed.
- [ ] If a compatibility PR was opened, squash-merge it into the synchronization branch.
- [ ] Run the validation scope agreed with maintainers, including high-resolution validation when requested.
- [ ] Merge the synchronization PR into `master` with a merge commit; do not squash it.
- [ ] Follow the release-note requirement in the contributing guide and PR template, and link the synchronization and compatibility PRs.
- [ ] Do not document remote names, upstream refs, commands or synchronization frequency unless maintainers confirm them.
