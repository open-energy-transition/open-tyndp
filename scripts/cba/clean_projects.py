# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT
"""
Extracts and cleans CBA transmission and storage projects from Excel exports.

Reads transmission projects from the "Trans.Projects" sheet of the CBA projects Excel file.
For projects with multiple borders (newline-separated in the Excel), the script explodes
these into separate rows, creating one row per border. Bus codes are extracted from the
border strings (expected format: "BUS0-BUS1") and rows are filtered out with a warning
when the format does not match, when either bus is absent from the TYNDP node list, or
when the capacity is missing or zero in both directions.

Projects that are also in the CBA reference grid workbook (with our corrections) take their
borders and capacities from that workbook instead of the projects Excel file. If a project
is in several years, the latest year is used. This way, PINT adds the same capacity that
TOOT takes out.

Reads storage projects from the "Stor.Projects" sheet. Each project's country is mapped
to a representative electricity bus. The TYNDP 2026 data export has no reference-grid flags for
storage projects, so TOOT or PINT is approximated from the project status and commissioning
year (see `build_storage_method_assignments`). Taking a storage project out of the network
is not implemented yet, so storage projects with the TOOT method are not solved. They are
listed in `cba_projects_not_assessed.csv` instead.

A transmission project with the TOOT method is also not solved when there is nothing to take
out. TOOT removes the capacity of the project in the reference grid, but never more than the
total of the link is above its 2025 capacity. When no link of the project has a total above
its 2025 capacity, nothing is removed, the project network equals the reference network and
all indicators would be exactly zero. For example, project t132 has 1400 MW on BE00-DE00 in
the reference grid, but the total of that link is 1000 MW, the same as in 2025.

Projects that cannot be assessed for a reason the data does not show, for example a solve
that is known to fail, are listed by hand in `data/cba/cba_projects_skipped.csv` and are not
solved either.

Projects that cannot be modelled are dropped and listed in `cba_projects_not_assessed.csv`,
once per planning horizon and without a method. A transmission project cannot be modelled when
its border is not written as two nodes, a node is not in the model, or it has no capacity. A
storage project cannot be modelled when its technology is unknown, its country is not in the
model, or it has no discharge or energy capacity.

Custom PINT transmission projects can be configured using `data/cba/custom_projects/transmission_projects.csv`. With it,
the user can modify existing projects and add new ones. Transmission capacities are in MW.

- Using an existing PINT combination (`project_id`, `bus0`, `bus1`), the user can overwrite any
  field of an existing project with a custom value. Not all fields need to be specified; leaving
  a field empty keeps its existing value.

- New projects must use a new `project_id` and are added as PINT links.

**Inputs**

- `rules.retrieve_tyndp_2026_cba_projects.output.transmission`: TYNDP 2026 Excel export of the transmission projects
- `rules.retrieve_tyndp_2026_cba_projects.output.storage`: TYNDP 2026 Excel export of the storage projects
- `rules.retrieve_tyndp_2026.output.nodes`: TYNDP 2026 electricity node list (onshore and offshore) used to validate borders
- `rules.retrieve_tyndp_2026_cba_reference_grid.output.elec_reference_grid`: TYNDP 2026 CBA electricity reference grid, used to assign the TOOT/PINT method per project and planning horizon, and as the source of the borders and capacities of the projects in it. Projects in the corrected reference grid of a planning horizon are TOOT, all others are PINT
- `data/cba/cba_transmission_project_corrections.csv`: Manually curated bus0/bus1/p_nom corrections for CBA projects, applied in place of the corresponding raw Excel or reference grid entries. All rows of a corrected project are replaced, so a correction lists every border of the project
- `data/cba/cba_reference_grid_corrections.csv`: Manual corrections of the CBA reference grid (2025 capacity, total or project capacity per border and year), applied before the project borders are taken from the grid and before TOOT or PINT is assigned
- `data/cba/cba_storage_project_corrections.csv`: Manually curated corrections of single fields (`bus`, `e_nom_gwh`, `lifetime_years`) of storage projects, one row per fix with a note. An empty value sets the field to missing, so the default lifetime applies
- `data/cba/cba_projects_skipped.csv`: Projects listed by hand that are not solved in a planning horizon, with a short reason and a note that explains it
- `data/cba/custom_projects/transmission_projects.csv`: File used to configure custom transmission projects. With it, the user can modify existing projects and add new ones.
- `data/cba/custom_projects/generators_static.csv`: File used to configure custom generators. With it, user can modify static attributes of existing or new generators attached to a transmission / storage project.
- `data/cba/custom_projects/generators_dynamic.csv`: File used to configure custom generators. With it, user can modify dynamic attributes of existing or new generators attached to a transmission / storage project.

**Outputs**

- `resources/cba/transmission_projects.csv`: Cleaned CSV with columns:
  - `project_id`: Integer project identifier
  - `project_name`: Project name
  - `is_crossborder`: Whether the project is reported as cross-border
  - `border`: Border string in format "BUS0-BUS1"
  - `p_nom 0->1`: Transfer capacity increase from bus0 to bus1 (MW)
  - `p_nom 1->0`: Transfer capacity increase from bus1 to bus0 (MW)
  - `bus0`: Source bus code
  - `bus1`: Destination bus code
  - `length_km`: Total route length in km; only set by custom projects, as the TYNDP 2026 export reports no lengths
  - `capex_meur`: Total estimated CAPEX in MEUR; only set by custom projects
  - `underwater_fraction`: Fraction of route that is offshore cable; only set by custom projects

- `resources/cba/storage_projects.csv`: Cleaned CSV with columns:
  - `project_id`: Integer project identifier
  - `project_name`: Project name
  - `capex_meur`: Estimated total CAPEX in MEUR
  - `opex_meur_per_year`: Estimated annual OPEX in MEUR/year
  - `p_nom_discharge`: Total turbining/discharge capacity (MW)
  - `e_nom_gwh`: Storage capacity (GWh)
  - `p_nom_charge`: Total pumping/charge capacity (MW)
  - `roundtrip_efficiency`: Roundtrip efficiency (fraction)
  - `lifetime_years`: Operational lifetime (years); missing or zero values are replaced with `cba.storage.default_lifetime`
  - `carrier`: PyPSA carrier name for the storage technology
  - `bus`: Representative electricity bus for the project's country
  - `status`: Project status
  - `commissioning_year`: First year found in the commissioning date estimated by the promoter

- `resources/cba/cba_project_methods.csv`: Table defining the assignment method of each project. Only
  projects that can be assessed are listed, so only these are solved.

- `resources/cba/cba_projects_not_assessed.csv`: Projects that cannot be assessed in a planning
  horizon, with the columns of `cba_project_methods.csv` and the `reason`. Projects that cannot be
  modelled have no method.

- `resources/cba/generator_projects_static.csv`: Cleaned CSV of custom generators, one row per generator, with columns:
  - `project_name`: Name of the project the generator is grouped with
  - `project_type`: Type of that project, `t` for transmission or `s` for storage
  - `project_id`: Integer identifier of that project
  - `generator_name`: Generator name, unique within a project
  - `carrier`: PyPSA carrier name of the generator
  - `bus`: Electricity bus the generator is attached to
  - `p_nom`: Nominal capacity (MW)
  - `marginal_cost`: Marginal cost (EUR/MWh); missing values are replaced with 0
  - `capital_cost`: Capital cost (EUR/MW); missing values are replaced with 0
  - `efficiency`: Conversion efficiency (fraction); missing values are replaced with 1

- `resources/cba/generator_projects_dynamic.csv`: Time-varying attributes of the same generators, in wide format with
  a two-row header and the snapshots as index:
  - Row 1: `mapping_id` of the generator the column belongs to having the format `<project_type><project_id>_<generator_name>`
  - Row 2: PyPSA `Generator` input timeseries attribute the column provides (e.g. `p_max_pu`, `p_min_pu`, `efficiency`, `marginal_cost`, `p_set`)

"""

import logging
from pathlib import Path

import country_converter as coco
import pandas as pd

from scripts._helpers import configure_logging, set_scenario_config
from scripts.cba._helpers import (
    get_capacity_to_remove,
    get_projects_in_reference_grid,
    get_pypsa_dynamic_attributes,
    read_csv_or_excel,
    read_reference_grid,
    read_reference_grid_sheet,
)
from scripts.sb._helpers import format_bz_names

logger = logging.getLogger(__name__)

STORAGE_CORRECTION_FIELDS = ("bus", "e_nom_gwh", "lifetime_years")
MAX_LIFETIME_YEARS = 150
MAX_STORAGE_HOURS = {"battery": 12, "hydro-phs": 1000}
COMMISSIONING_COLUMN = "Commissioning Year estimated by the promoter"

TRANSMISSION_PROJECTS_COLUMN_MAP = {
    "Project ID": "project_id",
    "Project Name": "project_name",
    "Is the project cross-border?": "is_crossborder",
    "Border": "border",
    "Transfer capacity increase A-B (MW)": "p_nom 0->1",
    "Transfer capacity increase B-A (MW)": "p_nom 1->0",
}

STORAGE_PROJECTS_COLUMN_MAP = {
    "Project ID": "project_id",
    "Project Name": "project_name",
    "Country": "country",
    "Storage technology": "technology",
    "Commissioning year estimated by the promoter(s)": "commissioning_year",
    "Status": "status",
    "Estimated CAPEX (Meuro)": "capex_meur",
    "Estimated OPEX (Meuro/year)": "opex_meur_per_year",
    "Total turbining capacity (MW)": "p_nom_discharge",
    "Total Pumping Capacity of Pump Storage (MW)": "p_nom_charge",
    "Storage Capacity (GWh)": "e_nom_gwh",
    "Roundtrip efficiency (%)": "roundtrip_efficiency",
    "Operational lifetime (Years)": "lifetime_years",
}

STORAGE_TOOT_CRITERIA = {
    2030: ({"Under Construction", "In Permitting"}, 2030),
    2040: (
        {"Under Construction", "In Permitting", "Planned But Not Yet Permitting"},
        2035,
    ),
}


def load_storage_technology_carrier_map(carrier_mapping_fn: str) -> pd.Series:
    """
    Load the storage technology -> carrier mapping from the technology map CSV.

    Parameters
    ----------
    carrier_mapping_fn : str
        Path to `data/tyndp_technology_map.csv`.

    Returns
    -------
    pd.Series
        Mapping from `cba_storage_technology` (as reported in the CBA storage
        projects Excel export) to `open_tyndp_carrier`.
    """
    tech_map = pd.read_csv(carrier_mapping_fn)
    tech_map = tech_map.dropna(subset=["cba_storage_technology"])
    return tech_map.set_index("cba_storage_technology")["open_tyndp_carrier"]


def get_existing_buses(buses_fn: str) -> pd.Index:
    """
    Return the onshore and offshore electricity buses of the TYNDP 2026 node list,
    used to check the borders of the CBA projects.

    Parameters
    ----------
    buses_fn : str
        Path to the TYNDP 2026 node list ("LIST OF NODES.xlsx").

    Returns
    -------
    pd.Index
        Sorted bus names without duplicates.
    """
    sheets = pd.read_excel(
        buses_fn, sheet_name=["Electricity", "Electricity_Offshore"], usecols=["NODE"]
    )
    nodes = format_bz_names(pd.concat(sheets.values())["NODE"])
    return pd.Index(nodes, name="bus_ID").unique().sort_values()


def apply_cba_transmission_project_corrections(
    corrections_path: Path, projects: pd.DataFrame
) -> pd.DataFrame:
    """
    Replace bus0/bus1/p_nom of select projects with manually curated corrections.

    Parameters
    ----------
    corrections_path : Path
        Path to the file containing manual corrections.
    projects : pd.DataFrame
        List of transmission projects with their detailed characteristics.

    Returns
    -------
    pd.DataFrame
        List of transmission projects with corrected bus0, bus1 and p_nom values
        for the projects covered by the corrections.

    Raises
    ------
    ValueError
        If a corrected project is not in the transmission projects workbook.
    """

    # Read in CBA project corrections
    corrections = pd.read_csv(corrections_path)
    corrected_ids = corrections["project_id"].unique()
    unknown = pd.Index(corrected_ids).difference(projects["project_id"])
    if not unknown.empty:
        raise ValueError(
            f"Projects {unknown.tolist()} in {corrections_path} are not in the transmission projects."
        )

    logger.info(
        "\n============ Applying CBA project corrections ============\n"
        "Applying CBA project corrections to %d projects: %s \n",
        len(corrected_ids),
        ", ".join(corrected_ids.astype(str)),
    )

    # Add border column to corrections
    corrections["border"] = corrections.bus0 + "-" + corrections.bus1

    # Drop projects which are in corrections
    projects_reduced = projects[~projects.project_id.isin(corrected_ids)]

    # Add corrections
    return pd.concat(
        [projects_reduced, corrections.drop("notes", axis=1)], ignore_index=True
    ).sort_values(by="project_id")


def log_dropped_projects(
    reason: str, before: pd.DataFrame, after: pd.DataFrame
) -> None:
    """
    Log the projects that a cleaning step drops, and the borders it drops from projects
    that are kept.
    """
    dropped = before.loc[~before.index.isin(after.index)]
    if dropped.empty:
        return
    kept = dropped["project_id"].isin(after["project_id"])
    borders = dropped.loc[kept]
    logger.info(
        "Dropped for %s: projects %s; borders of kept projects %s",
        reason,
        dropped.loc[~kept, "project_id"].unique().tolist(),
        [f"{i} {b}" for i, b in zip(borders["project_id"], borders["border"])],
    )


def get_dropped_projects(
    before: pd.DataFrame, after: pd.DataFrame, existing_buses: pd.Index
) -> pd.DataFrame:
    """
    Return the transmission projects that the cleaning drops completely, and why they
    cannot be modelled.

    Parameters
    ----------
    before : pd.DataFrame
        Transmission projects before the cleaning, one row per project and border.
    after : pd.DataFrame
        Transmission projects after the cleaning.
    existing_buses : pd.Index
        Electricity buses as used in Open-TYNDP.

    Returns
    -------
    pd.DataFrame
        One row per dropped project with `project_id`, `project_name` and `reason`.
    """
    dropped = before.loc[~before["project_id"].isin(after["project_id"])]
    has_two_nodes = dropped["bus0"].notna() & dropped["bus1"].notna()
    in_model = dropped["bus0"].isin(existing_buses) & dropped["bus1"].isin(
        existing_buses
    )
    reason = (
        pd.Series(
            "cannot be modelled: the border is not written as two nodes",
            index=dropped.index,
        )
        .mask(
            has_two_nodes,
            "cannot be modelled: a node of the border is not in the model",
        )
        .mask(in_model, "cannot be modelled: no capacity")
    )
    return (
        dropped.assign(reason=reason)
        .groupby(["project_id", "project_name"], as_index=False, dropna=False)["reason"]
        .agg(lambda reasons: "; ".join(sorted(set(reasons))))
    )


def remove_unclear_border(
    projects: pd.DataFrame, existing_buses: pd.Index
) -> pd.DataFrame:
    """
    Remove projects defined by unclear borders from the list of projects.

    Parameters
    ----------
    projects : pd.DataFrame
        List of projects to assess.
    existing_buses : pd.Index
        List of existing buses.

    Returns
    -------
    pd.DataFrame
        Curated list of projects that only use existing buses.
    """

    # Get list of projects with known, unknown, or unparsed borders
    known = projects["bus0"].isin(existing_buses) & projects["bus1"].isin(
        existing_buses
    )
    unparsed = projects["bus0"].isna() | projects["bus1"].isna()
    unknown_bus = ~known & ~unparsed
    cols = ["project_id", "project_name", "is_crossborder", "border"]
    instruct = (
        "\n \nPlease add projects to data/cba/cba_transmission_project_corrections.csv to include them in "
        "the CBA.\n \nTo view the full list of affected projects, set `logging: level: DEBUG` "
        "in the configuration and"
        "\nrerun the Snakemake workflow with `-R clean_projects` in the command"
    )

    # Log warnings for projects with unparsed or unknown borders
    if unparsed.any():
        logger.warning(
            "\n============ Ignoring projects with unclear borders ============\n"
            "Ignoring %d out of %d project borders that are not reported as "
            "'<bus0>-<bus1>'. %s. \n",
            unparsed.sum(),
            len(projects),
            instruct,
        )
        logger.debug(
            "Project borders that are not reported as '<bus0>-<bus1>':\n%s",
            projects.loc[unparsed, cols]
            .sort_values(["is_crossborder", "border"], ascending=[False, True])
            .to_string(index=False, max_colwidth=40, line_width=100),
        )

    # Log warnings for projects with unknown bus codes
    if unknown_bus.any():
        logger.warning(
            "\n============ Ignoring projects with unknown bus codes ============\n"
            "Ignoring %d out of %d project borders that have bus codes that are missing "
            "from the node list. %s. \n",
            unknown_bus.sum(),
            len(projects),
            instruct,
        )
        logger.debug(
            "Project borders with bus codes that are missing from the node list:\n%s",
            projects.loc[unknown_bus, cols]
            .sort_values("border")
            .to_string(index=False, max_colwidth=40, line_width=100),
        )

    log_dropped_projects("unclear border", projects, projects.loc[known])
    return projects.loc[known]


def remove_no_capacity(projects: pd.DataFrame) -> pd.DataFrame:
    """
    Remove projects with no capacity (missing or zero in both directions) from the list of projects.

    Parameters
    ----------
    projects : pd.DataFrame
        List of projects to clean.

    Returns
    -------
    pd.DataFrame
        Curated list of projects with a defined capacity.
    """
    empty_capacity = projects[["p_nom 0->1", "p_nom 1->0"]].fillna(0).eq(0).all(axis=1)
    if empty_capacity.sum() > 0:
        logger.warning(
            "%d out of %d project borders have no capacity, ignoring them:\n%s",
            empty_capacity.sum(),
            len(empty_capacity),
            projects.loc[
                empty_capacity, ["project_id", "project_name", "border"]
            ].to_string(index=False, max_colwidth=40, line_width=100),
        )

    log_dropped_projects("no capacity", projects, projects.loc[~empty_capacity])
    return projects.loc[~empty_capacity]


def extract_transmission_projects(
    transmission_path: Path,
    corrections_path: Path,
    existing_buses: pd.Index,
    grid_fn: str,
    grid_corrections_fn: str,
    planning_horizons: list[int],
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Read and clean the transmission projects from the "Trans.Projects" sheet.

    Projects reporting several expected capacity increases are turned into one row per
    border. Projects that are also in the CBA reference grid workbook (with the
    corrections) take their borders and capacities from that workbook instead. If a project
    is in several years, the latest year is used. This way, PINT adds the same capacity
    that TOOT takes out. After that, the manual project corrections are applied, and they
    take priority. Rows are dropped when the border cannot be parsed or when no capacity
    is reported in either direction.

    Parameters
    ----------
    transmission_path : Path
        Path to the Excel export defining the transmission projects.
    corrections_path : Path
        Path to the file containing manual corrections.
    existing_buses : pd.Index
        Electricity buses as used in Open-TYNDP.
    grid_fn : str
        Path to the TYNDP 2026 CBA electricity reference grid workbook.
    grid_corrections_fn : str
        Path to our corrections of the reference grid workbook.
    planning_horizons : list[int]
        Planning horizons whose sheets of the reference grid workbook are read.

    Returns
    -------
    pd.DataFrame
        List of projects with their detailed characteristics. One row per project and border.
    pd.DataFrame
        Projects that are dropped completely, with the reason, see `get_dropped_projects`.
    """
    projects = (
        pd.read_excel(
            transmission_path,
            sheet_name="Trans.Projects",
            skiprows=1,
            usecols=list(TRANSMISSION_PROJECTS_COLUMN_MAP),
            na_values=["  "],
            true_values=["True", "WAHR"],
            false_values=["False", "FALSCH"],
        )
        .rename(columns=TRANSMISSION_PROJECTS_COLUMN_MAP)
        .dropna(how="all")  # contains many all nan rows
    )
    projects["project_id"] = projects["project_id"].astype(int)

    # The multiple lines columns in the "Expected transfer capacity increase" section
    # are exploded into separate rows
    multiline_columns = ["border", "p_nom 0->1", "p_nom 1->0"]
    projects = projects.assign(
        **{c: projects[c].str.split("\n") for c in multiline_columns}
    ).explode(multiline_columns)

    # For projects in the CBA reference grid workbook (with our corrections), use its
    # borders and capacities instead of those in the transmission projects workbook.
    # If a project is in several years, the latest year is used.
    grid_links = {}
    for horizon in sorted(planning_horizons):
        grid = read_reference_grid_sheet(grid_fn, horizon, grid_corrections_fn)
        grid = grid.set_index("Border").fillna(0)
        for project_id in grid.columns.str.extract(r"^P(\d+)_d$")[0].dropna():
            links = grid[[f"P{project_id}_d", f"P{project_id}_in"]].astype(int)
            links = links[links.gt(0).any(axis=1)]
            if not links.empty:
                grid_links[int(project_id)] = links.set_axis(
                    ["p_nom 0->1", "p_nom 1->0"], axis=1
                )
    grid_links = (
        pd.concat(grid_links, names=["project_id", "border"])
        .reset_index()
        .merge(
            projects[["project_id", "project_name", "is_crossborder"]].drop_duplicates(
                "project_id"
            )
        )
    )
    logger.info(
        "Taking the borders and capacities of these projects from the reference grid: "
        f"{grid_links['project_id'].unique().tolist()}"
    )
    projects = pd.concat(
        [projects[~projects["project_id"].isin(grid_links["project_id"])], grid_links],
        ignore_index=True,
    )

    projects = projects.assign(
        **format_bz_names(projects["border"]).str.extract(
            r"(?P<bus0>[A-Za-z0-9_]{4,}) ?- ?(?P<bus1>[A-Za-z0-9_]{4,})$"
        )
    )

    # Apply manual CBA project corrections
    corrected = apply_cba_transmission_project_corrections(corrections_path, projects)

    # Clean the project list by removing projects with unclear borders
    projects = remove_unclear_border(corrected, existing_buses)

    # Several projects have capacities with "Up to ..."
    cols = ["p_nom 0->1", "p_nom 1->0"]
    up_to_projects = set()
    for col in cols:
        up_to = projects[col].str.startswith("Up to ", na=False)
        if up_to.any():
            projects.loc[up_to, col] = projects.loc[up_to, col].str[len("Up to ") :]
            up_to_projects.update(projects.loc[up_to, "project_name"])
    if up_to_projects:
        logger.info(
            f"Removed 'Up to ' capacity prefix from {len(up_to_projects)} projects:\n"
            + ", ".join(up_to_projects)
        )

    # convert to numeric
    projects[cols] = projects[cols].apply(pd.to_numeric, errors="coerce")

    # Remove projects with no or zero capacity
    projects = remove_no_capacity(projects)

    dropped = get_dropped_projects(corrected, projects, existing_buses)
    projects = projects.assign(
        length_km=float("nan"),
        capex_meur=float("nan"),
        underwater_fraction=float("nan"),
    )
    return projects, dropped


def extract_custom_transmission_projects(
    custom_transmission_path: Path, existing_buses: pd.Index
) -> pd.DataFrame:
    """
    Extract custom transmission projects.

    Parameters
    ----------
    custom_transmission_path : Path
        File path to custom transmission projects.
    existing_buses : pd.Index
        List of existing buses.

    Returns
    -------
    pd.DataFrame
        Curated list of custom projects.
    """

    custom_transmission_projects = (
        read_csv_or_excel(
            custom_transmission_path,
        )
        .assign(border=lambda df: df.bus0 + "-" + df.bus1)
        .drop(["source", "further description"], axis=1, errors="ignore")
    )

    # Remove unclear borders
    custom_transmission_projects = remove_unclear_border(
        custom_transmission_projects, existing_buses
    )

    # Remove projects without capacity
    custom_transmission_projects = remove_no_capacity(custom_transmission_projects)

    # Remove projects without project_id
    mask_null = custom_transmission_projects.project_id.notnull()
    null_projects = custom_transmission_projects[~mask_null]
    if not null_projects.empty:
        logger.warning(
            f"Some custom projects have no project_id (mandatory field), ignoring them:\n{null_projects.to_string(index=False)}"
        )
    custom_transmission_projects = custom_transmission_projects[mask_null]
    custom_transmission_projects["project_id"] = custom_transmission_projects[
        "project_id"
    ].astype(int)

    # Remove projects with two identical buses
    mask_dup_buses = (
        custom_transmission_projects.bus0 != custom_transmission_projects.bus1
    )
    dup_projects = custom_transmission_projects[~mask_dup_buses]
    if not dup_projects.empty:
        logger.warning(
            f"Some custom projects have identical bus0 and bus1, ignoring them:\n{dup_projects.to_string(index=False)}"
        )
    custom_transmission_projects = custom_transmission_projects[mask_dup_buses]

    return custom_transmission_projects


def extract_custom_generators(
    custom_generators_static_path: str,
    custom_generator_dynamic_path: str,
    existing_buses: pd.Index,
    snapshot_year: int,
) -> tuple:
    """
    Extract custom generators associated with a transmission / storage project.

    Parameters
    ----------
    custom_generators_static_path: str
        Filepath for custom generators static attributes
    custom_generators_dynamic_path: str
        Filepath for custom generators dynamic attributes
    existing_buses: pd.Index
        List of existing buses
    snapshot_year: int
        Year of the configured snapshots, which the dynamic attributes are shifted to

    Returns
    -------
        tuple
            custom_gens_static: pd.DataFrame
                Pandas dataframe of static attributes of custom generators
            custom_gens_dynamic: pd.DataFrame
                Pandas dataframe of dynamic attributes of custom generators
    """

    custom_gens_static = read_csv_or_excel(custom_generators_static_path).drop(
        ["source", "further description"], axis=1, errors="ignore"
    )

    custom_gens_dynamic = read_csv_or_excel(
        custom_generator_dynamic_path, header=[0, 1], index_col=0
    )

    if custom_gens_static.empty and custom_gens_dynamic.empty:
        logger.debug("No custom generators found.")
        return custom_gens_static, custom_gens_dynamic

    if custom_gens_static.empty:
        logger.warning(
            "No data found for static attributes of custom generators, only dynamic ones. The data for dynamic attributes will be ignored. Ensure both datasets are compatible."
        )
        # Dropping all rows from the dynamic dataframe to ensure that it is also ignored downstream
        custom_gens_dynamic = custom_gens_dynamic.head(0)
        return custom_gens_static, custom_gens_dynamic

    if custom_gens_dynamic.empty:
        logger.warning(
            "No data found for dynamic attributes of custom generators, only static ones. "
            "Time-varying generator attributes fall back to their static value where given, "
            "and to the PyPSA default otherwise. Ensure both datasets are compatible."
        )

    # Remove projects with no project ID
    mask_pid_null = custom_gens_static.project_id.isnull()
    if mask_pid_null.any():
        logger.warning(
            f"{mask_pid_null.sum()} custom generator(s) without project ID have been dropped"
        )
    custom_gens_static = custom_gens_static[~mask_pid_null].astype({"project_id": int})

    # Remove projects without an existing bus
    # TODO If generator is being added at a new bus, this bus should have already been listed under `custom_cba_buses.csv`
    mask_no_bus = ~custom_gens_static.bus.isin(existing_buses)
    if mask_no_bus.any():
        missing_buses = custom_gens_static.bus[mask_no_bus].unique().tolist()
        logger.warning(
            f"{mask_no_bus.sum()} custom generator(s) without existing bus have been dropped. Missing buses: {missing_buses}. "
            "If new bus being added, ensure that it has been added to 'custom_cba_buses.csv'"
        )
    custom_gens_static = custom_gens_static[~mask_no_bus]

    # Remove projects without a generator name
    mask_name_null = custom_gens_static.generator_name.isnull()
    if mask_name_null.any():
        logger.warning(
            f"{mask_name_null.sum()} custom generators without generator name have been dropped"
        )
    custom_gens_static = custom_gens_static[~mask_name_null]

    # Remove projects whose project_type is not a `storage` or `transmission` (i.e. not `s` or `t`)
    mask_project_type = ~custom_gens_static.project_type.isin(["s", "t"])
    if mask_project_type.any():
        invalid_ids = custom_gens_static.project_id[mask_project_type].unique().tolist()
        logger.warning(
            f"{mask_project_type.sum()} custom generator(s) with a malformed project project_type have been dropped. "
            f"Expected the project_type to be 's' or 't', Invalid Project IDs: {invalid_ids}"
        )
    custom_gens_static = custom_gens_static[~mask_project_type]

    custom_gens_static["mapping_id"] = (
        custom_gens_static["project_type"]
        + custom_gens_static["project_id"].astype(str)
        + "_"
        + custom_gens_static["generator_name"]
    )

    # Remove duplicate mapping id - subset of `project_type`,`project id` and `generator name`
    mask_duplicate = custom_gens_static.duplicated(subset=["mapping_id"], keep="first")
    if mask_duplicate.any():
        duplicate_mapping_ids = custom_gens_static[mask_duplicate].mapping_id.tolist()
        logger.warning(
            f"Custom generators with duplicate mapping IDs have been dropped: {duplicate_mapping_ids}"
        )
    custom_gens_static = custom_gens_static[~mask_duplicate]

    # Set default marginal cost, capital cost and efficiency if these columns have no entries
    custom_gens_static = custom_gens_static.fillna(
        {"marginal_cost": 0, "capital_cost": 0, "efficiency": 1}
    )

    if custom_gens_static.empty:
        logger.warning(
            "No custom generators found after cleaning. The dynamic attributes will be ignored."
        )
        custom_gens_dynamic = custom_gens_dynamic.head(0)
        return custom_gens_static, custom_gens_dynamic

    # Process dynamic attributes
    # Drop null columns for dynamic attributes
    custom_gens_dynamic = custom_gens_dynamic.dropna(axis=1, how="all")

    static_mapping_ids = pd.Index(custom_gens_static["mapping_id"])
    dynamic_mapping_ids = custom_gens_dynamic.columns.get_level_values(0)

    # Projects without dynamic attributes keep their static values or PyPSA defaults
    missing_ids = static_mapping_ids.difference(dynamic_mapping_ids)
    if not missing_ids.empty:
        logger.warning(
            f"No dynamic attributes found for custom generator(s) {missing_ids.tolist()}. "
            "Their time-varying attributes fall back to their static value where given, "
            "and to the PyPSA default otherwise."
        )

    # Filter dynamic attributes of relevant projects extracted from static worksheet
    matched_ids = static_mapping_ids.intersection(dynamic_mapping_ids)
    custom_gens_dynamic = custom_gens_dynamic[matched_ids]

    # Filter out dynamic attributes that are not inputs that can be provided to PyPSA network
    dropped_attrs = custom_gens_dynamic.columns.get_level_values(1).difference(
        get_pypsa_dynamic_attributes("Generator")
    )
    if not dropped_attrs.empty:
        logger.warning(
            f"Dropped dynamic attributes {dropped_attrs.tolist()} as they are not PyPSA input attributes"
        )

    custom_gens_dynamic = custom_gens_dynamic.drop(dropped_attrs, axis=1, level=1)

    # Shift the dynamic attributes to the configured snapshot year
    if not custom_gens_dynamic.empty:
        custom_gens_dynamic.index = pd.to_datetime(custom_gens_dynamic.index)
        input_year = custom_gens_dynamic.index[0].year
        if input_year != snapshot_year:
            logger.info(
                f"Shifting dynamic attributes of custom generators from {input_year} to the configured snapshot year {snapshot_year}."
            )
            custom_gens_dynamic.index += pd.DateOffset(years=snapshot_year - input_year)

        # Snapshots can be duplicated by a leap day shifted onto 28 February
        duplicates = custom_gens_dynamic.index.duplicated(keep="first")
        if duplicates.any():
            logger.warning(
                f"Dropping {duplicates.sum()} duplicate snapshots from the dynamic attributes of custom generators, keeping the first occurrence."
            )
            custom_gens_dynamic = custom_gens_dynamic[~duplicates]

    return custom_gens_static, custom_gens_dynamic


def assign_country_bus(countries: pd.Series, existing_buses: pd.Index) -> pd.Series:
    """
    Assign each project's country name to a representative electrical bus.

    Country names (e.g. "Austria") are converted to ISO2 codes and matched
    against the bus prefix (e.g. "AT00"). Offshore buses are ignored. If a
    country has several buses, the alphabetically first one is used and a
    warning is logged.

    Parameters
    ----------
    countries : pd.Series
        Country names as given in the storage projects Excel sheet.
    existing_buses : pd.Index
        Electricity buses as used in Open-TYNDP.

    Returns
    -------
    pd.Series
        Bus code per project, aligned with ``countries``.
    """
    iso2 = pd.Index(coco.convert(countries.unique().tolist(), to="ISO2"))
    country_to_iso2 = dict(zip(countries.unique(), iso2))

    onshore_buses = existing_buses[~existing_buses.str.endswith("_OFF")]
    buses_by_country = onshore_buses.to_series().groupby(onshore_buses.str[:2])
    representative_bus = buses_by_country.first()

    multi_bus_countries = buses_by_country.nunique().loc[lambda s: s > 1]
    if not multi_bus_countries.empty:
        logger.warning(
            "%d countries have several electricity buses; assigning storage "
            "projects to the first bus alphabetically:\n%s",
            len(multi_bus_countries),
            representative_bus.loc[multi_bus_countries.index].to_string(),
        )

    bus = countries.map(country_to_iso2).map(representative_bus)
    unmatched = bus.isna()
    if unmatched.any():
        logger.warning(
            "%d storage projects could not be matched to a bus for countries:\n%s",
            unmatched.sum(),
            countries.loc[unmatched].unique(),
        )
    return bus


def apply_storage_project_corrections(
    projects: pd.DataFrame, corrections_path: str, existing_buses: pd.Index
) -> pd.DataFrame:
    """
    Replace the bus, energy capacity or lifetime of select storage projects with manually
    curated values. An empty value sets the field to missing, so the default applies.

    Parameters
    ----------
    projects : pd.DataFrame
        List of storage projects with their detailed characteristics.
    corrections_path : str
        Path to the file with the columns `project_id`, `field`, `value` and `note`.
    existing_buses : pd.Index
        Electricity buses as used in Open-TYNDP.

    Returns
    -------
    pd.DataFrame
        List of storage projects with the corrections applied.

    Raises
    ------
    ValueError
        If a field is not supported, a project is unknown, a project and field appear
        twice or a corrected bus does not exist.
    """
    corrections = pd.read_csv(corrections_path, dtype={"value": str})

    unsupported = set(corrections["field"]) - set(STORAGE_CORRECTION_FIELDS)
    unknown = set(corrections["project_id"]) - set(projects["project_id"])
    duplicated = corrections.loc[
        corrections.duplicated(["project_id", "field"]), "project_id"
    ]
    if unsupported or unknown or not duplicated.empty:
        raise ValueError(
            f"Invalid rows in {corrections_path}: unsupported fields {sorted(unsupported)}, "
            f"unknown projects {sorted(unknown)}, duplicated projects {duplicated.tolist()}"
        )

    projects = projects.set_index("project_id", drop=False)
    for field, rows in corrections.groupby("field"):
        values = rows.set_index("project_id")["value"]
        if field == "bus":
            invalid = values[~values.isin(existing_buses)]
            if not invalid.empty:
                raise ValueError(
                    f"Buses in {corrections_path} are not in the node list: {invalid.to_dict()}"
                )
        else:
            values = pd.to_numeric(values)
        projects.loc[values.index, field] = values

    logger.info(
        "Applied storage project corrections to %d projects: %s",
        corrections["project_id"].nunique(),
        ", ".join(corrections["project_id"].unique().astype(str)),
    )
    return projects.reset_index(drop=True)


def check_storage_projects(projects: pd.DataFrame) -> None:
    """
    Fail on implausible lifetimes. Warn on storage projects with a round-trip efficiency
    outside 0 to 1, or that can discharge at full power for more hours than
    `MAX_STORAGE_HOURS` allows for their technology.
    """
    too_long = projects.loc[
        projects["lifetime_years"] > MAX_LIFETIME_YEARS, "project_id"
    ]
    if not too_long.empty:
        raise ValueError(
            f"Storage projects {too_long.tolist()} have a lifetime above {MAX_LIFETIME_YEARS} years. "
            "Add them to data/cba/cba_storage_project_corrections.csv."
        )

    bad_efficiency = projects.loc[
        ~projects["roundtrip_efficiency"].between(0, 1, inclusive="right"), "project_id"
    ]
    if not bad_efficiency.empty:
        logger.warning(
            "Storage projects %s have a round-trip efficiency that is not between 0 and 1.",
            bad_efficiency.tolist(),
        )

    hours = projects["e_nom_gwh"] * 1000 / projects["p_nom_discharge"]
    too_many_hours = projects.loc[
        hours > projects["carrier"].map(MAX_STORAGE_HOURS), "project_id"
    ]
    if not too_many_hours.empty:
        logger.warning(
            "Storage projects %s can discharge at full power for longer than is plausible for their technology (maximum hours: %s).",
            too_many_hours.tolist(),
            MAX_STORAGE_HOURS,
        )


def extract_storage_projects(
    excel_path: Path,
    corrections_path: str,
    existing_buses: pd.Index,
    default_lifetime: float,
    technology_carrier_map: pd.Series,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Read and clean the storage projects from the "Stor.Projects" sheet.

    Each project's country is mapped to a representative electricity bus.
    Projects with an unknown technology, a country that is not in the model, or no
    discharge or energy capacity are dropped with a warning. Projects with a missing or
    zero operational lifetime get ``default_lifetime``.

    Parameters
    ----------
    excel_path : Path
        Path to the Excel export defining the storage projects.
    corrections_path : str
        Path to the file containing manual corrections.
    existing_buses : pd.Index
        Electricity buses as used in Open-TYNDP.
    default_lifetime : float
        Lifetime (years) used to replace missing or zero operational
        lifetimes reported in the Excel export.
    technology_carrier_map : pd.Series
        Mapping from `cba_storage_technology` to `open_tyndp_carrier`, as
        returned by `load_storage_technology_carrier_map`.

    Returns
    -------
    pd.DataFrame
        List of storage projects with their detailed characteristics, one row per project.
    pd.DataFrame
        One row per dropped project with `project_id`, `project_name` and `reason`.
    """
    projects = (
        pd.read_excel(
            excel_path,
            sheet_name="Stor.Projects",
            skiprows=1,
            usecols=list(STORAGE_PROJECTS_COLUMN_MAP),
        )
        .rename(columns=STORAGE_PROJECTS_COLUMN_MAP)
        .dropna(subset=["project_id"])
    )
    projects["project_id"] = projects["project_id"].astype(int)
    projects["roundtrip_efficiency"] = projects["roundtrip_efficiency"] / 100.0
    projects["status"] = projects["status"].str.strip()
    projects["commissioning_year"] = (
        projects["commissioning_year"]
        .astype(str)
        .str.extract(r"(20\d\d)", expand=False)
        .astype(float)
    )

    projects["carrier"] = projects["technology"].map(technology_carrier_map)
    projects["bus"] = assign_country_bus(projects["country"], existing_buses)
    projects = apply_storage_project_corrections(
        projects, corrections_path, existing_buses
    )

    reason = "cannot be modelled: " + (
        pd.Series(pd.NA, index=projects.index, dtype=object)
        .mask(projects["e_nom_gwh"].fillna(0).le(0), "no energy capacity")
        .mask(projects["p_nom_discharge"].fillna(0).le(0), "no discharge capacity")
        .mask(projects["bus"].isna(), "the country is not in the model")
        .mask(projects["carrier"].isna(), "unknown storage technology")
    )
    dropped = projects.loc[reason.notna(), ["project_id", "project_name"]].assign(
        reason=reason
    )
    if not dropped.empty:
        logger.warning(
            "%d out of %d storage projects cannot be modelled, ignoring them:\n%s",
            len(dropped),
            len(projects),
            dropped.join(projects["technology"]).to_string(
                index=False, max_colwidth=40
            ),
        )
    projects = projects.loc[reason.isna()]

    # Data quirk: project 1064 reports a negative pumping capacity
    projects["p_nom_charge"] = projects["p_nom_charge"].abs()

    # Data quirk: some projects report a missing or zero operational lifetime
    # (e.g. project 1076); fall back to default_lifetime in that case
    missing_lifetime = projects["lifetime_years"].isna() | (
        projects["lifetime_years"] <= 0
    )
    projects.loc[missing_lifetime, "lifetime_years"] = default_lifetime

    check_storage_projects(projects)

    return projects.drop(columns=["technology", "country"]), dropped


def build_storage_method_assignments(
    storage_projects: pd.DataFrame,
    planning_horizons: list[int],
) -> pd.DataFrame:
    """
    Define the assignment method of storage projects.

    The TYNDP 2026 export has no reference-grid flags for storage projects.
    Therefore, the CBA method is approximated from the project status and commissioning
    year, following the reference grid definition in the TYNDP 2026 Draft CBA
    Implementation Guidelines (p. 45):

    - 2030: TOOT if under construction or in permitting, and commissioned by 2030.
    - 2040 (uses the 2035 reference grid): TOOT if under construction, in permitting
      or planned but not yet permitting, and commissioned by 2035.
    - Otherwise PINT.

    Parameters
    ----------
    storage_projects : pd.DataFrame
        List of storage projects, along with their detailed characteristics,
        including the status and commissioning_year columns.
    planning_horizons : list[int]
        Planning horizons for which to assign a method.

    Returns
    -------
    pd.DataFrame
        Table defining the assignment method of each storage project.
    """
    rows = []
    for horizon in planning_horizons:
        if horizon not in STORAGE_TOOT_CRITERIA:
            raise ValueError(
                f"The method for storage projects is only defined for the planning horizons "
                f"{list(STORAGE_TOOT_CRITERIA)}, not for {horizon}."
            )
        statuses, max_year = STORAGE_TOOT_CRITERIA[horizon]
        is_toot = storage_projects["status"].isin(statuses) & (
            storage_projects["commissioning_year"] <= max_year
        )
        rows.append(
            storage_projects[["project_id", "project_name"]].assign(
                planning_horizon=horizon,
                method=is_toot.map({True: "toot", False: "pint"}),
            )
        )
    methods = pd.concat(rows, ignore_index=True)
    methods["project_type"] = "storage"
    return methods


def get_storage_toot_projects(methods: pd.DataFrame) -> pd.DataFrame:
    """
    Return the storage projects with the TOOT method, and why they cannot be assessed:
    taking a storage project out of the network is not implemented yet.
    """
    return methods.loc[
        (methods["project_type"] == "storage") & (methods["method"] == "toot")
    ].assign(reason="TOOT is not implemented for storage projects")


def get_toot_projects_without_capacity_to_remove(
    methods: pd.DataFrame, grid_fn: str, grid_corrections_fn: str
) -> pd.DataFrame:
    """
    Return the transmission projects with the TOOT method that would take nothing out of
    the reference network, and why they cannot be assessed.

    TOOT never removes more from a link than its total is above its 2025 capacity. If no
    link of the project has a total above its 2025 capacity, the project network would
    equal the reference network.

    Parameters
    ----------
    methods : pd.DataFrame
        Table defining the assignment method of each project.
    grid_fn : str
        Path to the TYNDP 2026 electricity reference grid workbook.
    grid_corrections_fn : str
        Path to the reference grid corrections.

    Returns
    -------
    pd.DataFrame
        Projects with the columns of `methods` and `reason`.
    """
    toot = methods.loc[
        (methods["project_type"] == "transmission") & (methods["method"] == "toot")
    ]
    grids = {
        horizon: read_reference_grid(grid_fn, horizon, grid_corrections_fn)
        for horizon in toot["planning_horizon"].unique()
    }
    removes_nothing = [
        get_capacity_to_remove(grids[horizon], project_id).sum() == 0
        for project_id, horizon in zip(toot["project_id"], toot["planning_horizon"])
    ]
    return toot.loc[removes_nothing].assign(
        reason="TOOT takes nothing out: the reference grid total is not above the 2025 "
        "capacity on any link of the project"
    )


def read_skipped_projects(skipped_fn: str, methods: pd.DataFrame) -> pd.DataFrame:
    """
    Return the projects listed by hand as not to be solved in a planning horizon, with
    their reason.

    Parameters
    ----------
    skipped_fn : str
        Path to the file with the columns `project_id`, `project_type`,
        `planning_horizon`, `reason` and `note`.
    methods : pd.DataFrame
        Table defining the assignment method of each project.

    Returns
    -------
    pd.DataFrame
        Projects with the columns of `methods` and `reason`.

    Raises
    ------
    ValueError
        If a listed project is not a CBA project in that planning horizon.
    """
    keys = ["project_id", "project_type", "planning_horizon"]
    skipped = pd.read_csv(skipped_fn).drop(columns="note")
    listed = methods.merge(skipped, on=keys)
    unknown = skipped.set_index(keys).index.difference(listed.set_index(keys).index)
    if not unknown.empty:
        raise ValueError(
            f"Projects in {skipped_fn} are not CBA projects in that planning horizon: "
            f"{unknown.tolist()}"
        )
    return listed


def remove_not_assessed_projects(
    methods: pd.DataFrame, not_assessed: pd.DataFrame
) -> pd.DataFrame:
    """
    Leave out the projects that cannot be assessed, so that they are not solved, and log
    them per planning horizon and reason.

    Parameters
    ----------
    methods : pd.DataFrame
        Table defining the assignment method of each project.
    not_assessed : pd.DataFrame
        Projects that cannot be assessed, with the columns of `methods` and `reason`.

    Returns
    -------
    pd.DataFrame
        Table defining the assignment method of each project that can be assessed.
    """
    keys = ["project_id", "project_type", "planning_horizon"]
    for (horizon, reason), group in not_assessed.groupby(
        ["planning_horizon", "reason"]
    ):
        logger.warning(
            "Not assessed in %d (%s): %s",
            horizon,
            reason,
            ", ".join(group["project_type"].str[0] + group["project_id"].astype(str)),
        )
    is_not_assessed = methods.set_index(keys).index.isin(
        not_assessed.set_index(keys).index
    )
    return methods.loc[~is_not_assessed]


def build_transmission_method_assignments(
    grid_fn: str,
    grid_corrections_fn: str,
    projects: pd.DataFrame,
    custom_transmission_projects: pd.DataFrame,
    planning_horizons: list[int],
) -> pd.DataFrame:
    """
    Determine the CBA assessment method for each project. The method is TOOT if the project
    is in the corrected reference grid of the planning horizon, else PINT.

    Parameters
    ----------
    grid_fn : str
        Path to the TYNDP 2026 electricity reference grid workbook.
    grid_corrections_fn : str
        Path to the reference grid corrections.
    projects: pd.DataFrame
        List of projects with their detailed characteristics.
    custom_transmission_projects: pd.DataFrame
        List of custom projects with their detailed characteristics.
    planning_horizons : list[int]
        Planning horizons for which to assign a method.

    Returns
    -------
    pd.DataFrame
        Table defining the assignment method of each project.
    """
    project_ids = pd.Index(
        pd.concat(
            [projects["project_id"], custom_transmission_projects["project_id"]]
        ).unique()
    )

    assigned = []
    for horizon in planning_horizons:
        grid = read_reference_grid(grid_fn, horizon, grid_corrections_fn)
        in_grid = get_projects_in_reference_grid(grid)

        # The capacity a link adds on top of 2025 should equal the sum of its projects
        added = grid["total"] - grid["ntc25"]
        in_projects = grid[in_grid].sum(axis=1)
        mismatch = added.index[added != in_projects]
        if not mismatch.empty:
            logger.warning(
                "In the %d reference grid, the capacity that these links add on top of 2025 is not the sum of their project capacities. TOOT removes at most the added capacity.\n%s",
                horizon,
                "\n".join(
                    f"{link}: adds {added[link]:.0f} MW, projects add "
                    f"{in_projects[link]:.0f} MW (projects "
                    f"{in_grid[grid.loc[link, in_grid].gt(0)].tolist()})"
                    for link in mismatch
                ),
            )

        missing = in_grid.difference(project_ids)
        if not missing.empty:
            logger.warning(
                "Projects %s are in the %d reference grid but not in the transmission projects, so they cannot be taken out with TOOT.",
                missing.tolist(),
                horizon,
            )
        methods = pd.DataFrame({"project_id": project_ids, "planning_horizon": horizon})
        methods["method"] = (
            methods["project_id"].isin(in_grid).map({True: "toot", False: "pint"})
        )
        assigned.append(methods)

    return pd.concat(assigned, ignore_index=True).assign(project_type="transmission")


def log_commissioning_vs_reference_grid(
    transmission_path: Path, methods: pd.DataFrame
) -> None:
    """
    Log the projects where the commissioning year in the transmission projects workbook
    and the reference grid disagree.
    """
    years = (
        pd.read_excel(
            transmission_path,
            sheet_name="Trans.Projects",
            skiprows=1,
            usecols=["Project ID", COMMISSIONING_COLUMN],
        )
        .dropna(subset=["Project ID"])
        .assign(
            project_id=lambda df: df["Project ID"].astype(int),
            year=lambda df: (
                df[COMMISSIONING_COLUMN]
                .astype(str)
                .str.extract(r"(20\d\d)", expand=False)
                .astype(float)
            ),
        )
        .groupby("project_id")["year"]
        .min()
    )
    methods = methods.assign(year=methods["project_id"].map(years)).dropna(
        subset=["year"]
    )
    for horizon, group in methods.groupby("planning_horizon"):
        pint_but_commissioned = group.loc[
            (group["method"] == "pint") & (group["year"] <= horizon), "project_id"
        ]
        toot_but_not_commissioned = group.loc[
            (group["method"] == "toot") & (group["year"] > horizon), "project_id"
        ]
        logger.info(
            "%d: projects commissioned by %d but not in the reference grid (PINT) %s; "
            "projects in the reference grid but commissioned after %d (TOOT) %s",
            horizon,
            horizon,
            sorted(pint_but_commissioned.astype(int)),
            horizon,
            sorted(toot_but_not_commissioned.astype(int)),
        )


def apply_custom_projects(
    projects: pd.DataFrame, custom_projects: pd.DataFrame, methods: pd.DataFrame
) -> pd.DataFrame:
    """
    Apply custom PINT project modifications to a list of projects.

    Parameters
    ----------
    projects : pd.DataFrame
        Base list of projects.
    custom_projects : pd.DataFrame
        Custom project modifications.
    methods : pd.DataFrame
        DataFrame of projects with the corresponding method to apply.

    Returns
    -------
    pd.DataFrame
        Updated list of projects with custom project modifications applied (if applicable).
    """

    # Validate inputs
    if custom_projects.empty:
        return projects

    idx = ["project_id", "bus0", "bus1"]

    mask_toot = custom_projects["project_id"].isin(
        methods.query("method=='toot'").project_id
    )
    custom_toot = custom_projects[mask_toot]
    custom_projects = custom_projects[~mask_toot]
    if not custom_toot.empty:
        logger.warning(
            f"Custom projects must refer to PINT projects. The following rows are ignored "
            f"because they refer to TOOT projects in at least one planning horizon:\n"
            f"{custom_toot[idx].to_string(index=False)}"
        )

    def set_valid_index(df: pd.DataFrame, is_custom: bool) -> pd.DataFrame:
        try:
            return df.set_index(idx, verify_integrity=True).sort_index()
        except ValueError as e:
            malformed = df.loc[df[idx].duplicated(), idx].to_string(index=False)
            label = "Custom projects" if is_custom else "Projects"
            raise ValueError(
                f"{label} must define a unique set of project_id, bus0 and bus1, but the "
                f"following rows have duplicated keys:\n{malformed}"
            ) from e

    custom_projects = set_valid_index(custom_projects, is_custom=True)
    projects = set_valid_index(projects, is_custom=False)

    # Identify existing and new projects
    new_projects = custom_projects.index.difference(projects.index)
    existing_projects = custom_projects.index.intersection(projects.index)

    # Fill missing values using existing projects
    custom_projects = custom_projects.reindex(columns=projects.columns).fillna(projects)
    custom_projects["is_crossborder"] = (
        custom_projects["is_crossborder"].fillna(True).astype(bool)
    )
    custom_projects = custom_projects.fillna(0).infer_objects(copy=False)

    # Overwrite unique pairs of (project_id, bus0, bus1)
    projects.loc[existing_projects] = custom_projects.loc[existing_projects]

    # Add projects that don't already exist
    if len(new_projects) > 0:
        projects = pd.concat([projects, custom_projects.loc[new_projects]])

    return projects.reset_index()


if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake(
            "clean_projects", run="NT", configfiles=["config/config.tyndp.yaml"]
        )

    configure_logging(snakemake)
    set_scenario_config(snakemake)

    # File paths
    transmission_path = Path(snakemake.input.transmission)
    storage_path = Path(snakemake.input.storage)
    custom_transmission_path = Path(snakemake.input.custom_transmission)
    custom_generators_static_path = Path(snakemake.input.custom_generators_static)
    custom_generators_dynamic_path = Path(snakemake.input.custom_generators_dynamic)
    corrections_path = snakemake.input.cba_transmission_project_corrections

    # Get existing buses
    existing_buses = get_existing_buses(snakemake.input.buses)

    # Transmission projects
    transmission_projects, dropped_projects = extract_transmission_projects(
        transmission_path,
        corrections_path,
        existing_buses,
        snakemake.input.elec_reference_grid,
        snakemake.input.cba_reference_grid_corrections,
        snakemake.params.planning_horizons,
    )

    # Custom transmission projects
    custom_transmission_projects = extract_custom_transmission_projects(
        custom_transmission_path, existing_buses
    )

    # Custom generators
    # TODO Ensure custom buses have already been extracted and grouped under existing_buses
    custom_gens_static, custom_gens_dynamic = extract_custom_generators(
        custom_generators_static_path,
        custom_generators_dynamic_path,
        existing_buses,
        pd.Timestamp(snakemake.params.snapshots["start"]).year,
    )

    # Method definition (PINT / TOOT) for transmission projects
    transmission_methods = build_transmission_method_assignments(
        snakemake.input.elec_reference_grid,
        snakemake.input.cba_reference_grid_corrections,
        transmission_projects,
        custom_transmission_projects,
        snakemake.params.planning_horizons,
    )

    log_commissioning_vs_reference_grid(transmission_path, transmission_methods)

    # Apply custom projects
    transmission_projects = apply_custom_projects(
        transmission_projects, custom_transmission_projects, transmission_methods
    )

    transmission_projects.to_csv(snakemake.output.transmission_projects, index=False)

    # Storage projects
    # TODO Add overwrite_projects for storage projects
    technology_carrier_map = load_storage_technology_carrier_map(
        snakemake.input.carrier_mapping
    )
    storage_projects, dropped_storage_projects = extract_storage_projects(
        storage_path,
        snakemake.input.cba_storage_project_corrections,
        existing_buses,
        snakemake.params.storage_default_lifetime,
        technology_carrier_map,
    )
    storage_projects.to_csv(snakemake.output.storage_projects, index=False)

    # Method definition (PINT / TOOT) for storage projects
    storage_methods = build_storage_method_assignments(
        storage_projects, snakemake.params.planning_horizons
    )

    methods = pd.concat([transmission_methods, storage_methods], ignore_index=True)
    not_assessed = pd.concat(
        [
            get_storage_toot_projects(methods),
            get_toot_projects_without_capacity_to_remove(
                methods,
                snakemake.input.elec_reference_grid,
                snakemake.input.cba_reference_grid_corrections,
            ),
            read_skipped_projects(snakemake.input.cba_projects_skipped, methods),
            pd.concat(
                [
                    dropped_projects.assign(project_type="transmission"),
                    dropped_storage_projects.assign(project_type="storage"),
                ]
            ).merge(
                transmission_methods[["planning_horizon"]].drop_duplicates(),
                how="cross",
            ),
        ],
        ignore_index=True,
    )
    not_assessed.to_csv(snakemake.output.not_assessed, index=False)
    methods = remove_not_assessed_projects(methods, not_assessed)
    methods.to_csv(snakemake.output.methods, index=False)

    custom_gens_static.to_csv(snakemake.output.generator_projects_static, index=False)

    custom_gens_dynamic.to_csv(snakemake.output.generator_projects_dynamic)
