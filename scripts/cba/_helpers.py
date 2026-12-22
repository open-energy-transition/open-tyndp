# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT

import fnmatch
import logging
import random
import re
from pathlib import Path
from typing import Literal

import pandas as pd
import pypsa

from scripts.add_electricity import calculate_annuity
from scripts.sb._helpers import MODEL_SOURCE, extract_grid_data_tyndp, format_bz_names

logger = logging.getLogger(__name__)

# Source label of the reference CBA indicators
REFERENCE_SOURCE = "TYNDP 2024"

# Planning horizons with reference CBA values; other horizons use the 2040 values
REFERENCE_HORIZONS = [2030, 2040]

# Subindices holding the representative value of an indicator, empty for most Open-TYNDP indicators
CENTRAL_SUBINDICES = ["mean", "central", "explicit", ""]

GRID_VALUE_COLUMNS = {
    "ntc25": ("TY2026_2025TY Direct NTC (MW)", "TY2026_2025TY Indirect NTC (MW)"),
    "total": ("Summary Direction 1", "Summary Direction 2"),
}


def get_storage_attrs(project: pd.Series, discount_rate: float) -> dict:
    """
    Return sized bus/link/store attributes for a new CBA storage project.

    All costs and capacities are taken directly from the CBA storage projects
    Excel export (via ``project``), rather than from the technology cost
    tables, since project-level CAPEX and OPEX are reported explicitly.
    CAPEX is annualized using the project's operational lifetime (already
    cleaned up in clean_projects.py, i.e. missing or zero values replaced
    with default_lifetime) and ``discount_rate``; the already-annual OPEX is
    added on top (matching how `capital_cost` is built from investment + FOM
    in process_cost_data.py). The combined annualized cost is booked entirely
    on the Store (in EUR/MWh/yr) so it is only counted once; both links get
    zero capital cost.

    For pumped hydro, the storage capacity is the electricity delivered when
    the reservoir is emptied, as for existing pumped hydro in Scenario Building.
    So the charger takes the full round-trip loss and the discharger has an
    efficiency of 1. Other technologies split the loss evenly.

    Parameters
    ----------
    project : pd.Series
        Row from storage_projects with columns p_nom_discharge, p_nom_charge,
        e_nom_gwh, roundtrip_efficiency, capex_meur, opex_meur_per_year,
        carrier, and operational lifetime in years under "lifetime_years".
    discount_rate : float
        Discount rate used to annualize the project's CAPEX.

    Returns
    -------
    dict
        Dictionary with keys p_nom_discharge, p_nom_charge, e_nom,
        efficiency_charge, efficiency_discharge, and capital_cost_per_mwh.
    """
    annuity = calculate_annuity(project["lifetime_years"], discount_rate)
    annualized_capex = project["capex_meur"] * 1e6 * annuity
    annual_opex = project["opex_meur_per_year"] * 1e6
    annualized_cost = annualized_capex + annual_opex

    p_nom_discharge = float(project["p_nom_discharge"])
    p_nom_charge = float(project["p_nom_charge"])
    e_nom = float(project["e_nom_gwh"]) * 1e3  # GWh -> MWh

    capital_cost_per_mwh = annualized_cost / e_nom if e_nom > 0 else 0.0

    roundtrip = project["roundtrip_efficiency"]
    if project["carrier"] == "hydro-phs":
        efficiency_charge, efficiency_discharge = roundtrip, 1.0
    else:
        efficiency_charge = efficiency_discharge = roundtrip**0.5

    return dict(
        p_nom_discharge=p_nom_discharge,
        p_nom_charge=p_nom_charge,
        e_nom=e_nom,
        efficiency_charge=efficiency_charge,
        efficiency_discharge=efficiency_discharge,
        capital_cost_per_mwh=capital_cost_per_mwh,
    )


def get_transmission_attrs(project: pd.Series, costs: pd.DataFrame) -> dict:
    """
    Return length, underwater_fraction, and capital_cost for a new DC link.

    The capital_cost is computed using the same per-km formula as
    `add_electricity.py` to ensure consistency with existing network
    links:

    `capital_cost = length * ((1 - uf) * overhead + uf * submarine) + inverter`

    Parameters
    ----------
    project : pd.Series
        Row from transmission_projects with columns length_km and
        underwater_fraction.
    costs : pd.DataFrame
        Technology costs table (indexed by technology name) with a
        `capital_cost` column containing annualized EUR/MW or EUR/MW/km
        values.

    Returns
    -------
    dict
        Dictionary with keys length, underwater_fraction, and capital_cost.
    """
    length = float(project.get("length_km", 0))
    uf = float(project.get("underwater_fraction", 0))
    length = 0.0 if pd.isna(length) else length
    uf = 0.0 if pd.isna(uf) else uf
    overhead = costs.at["HVDC overhead", "capital_cost"]
    submarine = costs.at["HVDC submarine", "capital_cost"]
    inverter = costs.at["HVDC inverter pair", "capital_cost"]
    capital_cost = length * ((1.0 - uf) * overhead + uf * submarine) + inverter
    return dict(length=length, underwater_fraction=uf, capital_cost=capital_cost)


def filter_projects_by_specs(
    project_list: list[str], spec_list: list[str] | str | None
) -> list[str]:
    """
    Filter projects based on specifications with inclusions and exclusions.

    Supports:
    - Single projects: 't1', 's4'
    - Ranges: 't20-t25', 's4-s6'
    - Globs: 's*', 't1*'
    - Exclusions: '-t22', '-s5'
    - Exclusion ranges: '-t22-t25'
    - Exclusion globs: '-s*'

    The function operates in two modes:
    - Inclusion mode (default): Start with empty set, add specified projects
    - Removal mode: Start with all projects, remove specified ones (when first spec starts with '-')

    Parameters
    ----------
    project_list : list[str]
        List of all available project names to filter from.
    spec_list : list[str], str, or None
        List of specifications, a single specification string, or None to return all projects.

    Returns
    -------
    list[str]
        Filtered list of projects, preserving order from project_list

    Examples
    --------
    >>> filter_projects_by_specs(['t20', 't21', 't22', 't23'], ['t20-t22'])
    ['t20', 't21', 't22']

    >>> filter_projects_by_specs(['t20', 't21', 't22', 't23'], 't20-t22')
    ['t20', 't21', 't22']

    >>> filter_projects_by_specs(['t20', 't21', 't22', 't23'], ['t20-t23', '-t22'])
    ['t20', 't21', 't23']

    >>> filter_projects_by_specs(['t1', 't2', 't3', 't4'], ['-t2', '-t3'])
    ['t1', 't4']

    >>> filter_projects_by_specs(['t1', 's1', 's2'], ['s*'])
    ['s1', 's2']
    """

    if not spec_list:
        return project_list

    if isinstance(spec_list, str):
        spec_list = [spec_list]

    projects = set()
    range_pattern = re.compile(r"^([a-z])(\d+)-\1(\d+)$")

    removals = spec_list[0].startswith("-")

    for spec in spec_list:
        # Check if this is an exclusion
        if spec.startswith("-"):
            spec = spec[1:]
            op = projects.discard if not removals else projects.add
        else:
            op = projects.add if not removals else projects.discard

        # Try to match range pattern
        match = range_pattern.match(spec)
        if match:
            prefix = match.group(1)
            start = int(match.group(2))
            end = int(match.group(3))

            for i in range(start, end + 1):
                op(f"{prefix}{i}")
        elif any(c in spec for c in "*?["):
            # Glob pattern
            for p in fnmatch.filter(project_list, spec):
                op(p)
        else:
            # Single project
            op(spec)

    if not removals:
        filtered_list = [p for p in project_list if p in projects]
    else:
        filtered_list = [p for p in project_list if p not in projects]

    if not filtered_list:
        raise ValueError(f"Project specification {spec_list} selects no projects.")
    return filtered_list


# Generate random hexcode for assigning color to a new carrier
# Existing color codes are excluded
def generate_unique_hex(carrier: str, excluded_colors: list[str]) -> str:
    """
    Generate a unique hex color code for a given carrier, ensuring it does not conflict with existing colors.

    Parameters
    ----------
    carrier : str
        The name of the carrier for which to generate a color.
    excluded_colors : list[str]
        A list of hex color codes that should be avoided.

    Returns
    -------
    str
        A unique hex color code in the format '#RRGGBB'.
    """
    rng = random.Random(carrier)
    while True:
        # Generate a 6-digit hex code
        hex_color = f"#{rng.randint(0, 0xFFFFFF):06x}"

        # Check if the code is in the exclusion list
        if hex_color not in excluded_colors:
            return hex_color


def get_pypsa_dynamic_attributes(component: str) -> list[str]:
    """
    Return a list of PyPSA dynamic attributes that can be provided as input.

    These attributes are derived from the PyPSA defaults for the Generator
    component, specifically those that are marked as varying and have a status
    starting with "Input".

    Parameters
    ----------
    component: str
        PyPSA component to filter

    Returns
    -------
    list[str]
        List of PyPSA dynamic attribute names.
    """
    defaults = pypsa.Network().components[component].defaults
    return defaults.index[
        defaults.varying & defaults.status.str.startswith("Input")
    ].tolist()


def read_csv_or_excel(
    path: Path, prefer: Literal["csv", "xlsx"] = "xlsx", **kwargs
) -> pd.DataFrame:
    """
    Read a table either as XLSX or CSV, preferring specified type over the other if it exists.

    Parameters
    ----------
    path : Path
        Path to the table. Used as the fallback when no file of the preferred
        format shares its stem.
    prefer : {"csv", "xlsx"}
        Format to look for first.
    **kwargs
        Keyword arguments passed on to the pandas reader.

    Returns
    -------
    pd.DataFrame
        Contents of the file that was read.
    """
    preferred = path.with_suffix(f".{prefer}")
    if preferred != path and preferred.exists():
        path = preferred
    reader = pd.read_excel if path.suffix == ".xlsx" else pd.read_csv
    return reader(path, **kwargs)


def apply_reference_grid_corrections(
    grid: pd.DataFrame, corrections_fn: str, horizon: int
) -> pd.DataFrame:
    """
    Replace values in one year of the reference grid with the manual corrections.

    Parameters
    ----------
    grid : pd.DataFrame
        Sheet `Year_{horizon}` of the reference grid workbook, with the model's node names.
    corrections_fn : str
        Path to the reference grid corrections. Each row gives the year (`horizon`,
        empty for all years), the border with the model's node names, e.g. `GB00` and
        not `UK00` (`border`), what to change (`column`: `ntc25` for the 2025 capacity,
        `total` for the total of the year, or `P<id>` for the capacity of project
        `<id>`) and the new values in both directions (`direction_1`, `direction_2`).
    horizon : int
        Planning horizon of the sheet.

    Returns
    -------
    pd.DataFrame
        Sheet with the corrected values. A project column that is not in the sheet is
        added.
    """
    corrections = pd.read_csv(corrections_fn)
    corrections = corrections[
        corrections["horizon"].isna() | (corrections["horizon"] == horizon)
    ]
    invalid_columns = corrections.loc[
        ~corrections["column"].str.fullmatch(r"ntc25|total|P\d+"), "column"
    ]
    unknown_borders = set(corrections["border"]) - set(grid["Border"])
    if not invalid_columns.empty or unknown_borders:
        raise ValueError(
            f"Invalid rows in {corrections_fn} for {horizon}: columns "
            f"{invalid_columns.tolist()}, borders not in the reference grid {sorted(unknown_borders)}."
        )
    columns = corrections["column"].map(
        lambda c: list(GRID_VALUE_COLUMNS.get(c, (f"{c}_d", f"{c}_in")))
    )
    new_columns = (
        columns.explode().drop_duplicates().loc[lambda s: ~s.isin(grid.columns)]
    )
    grid = grid.reindex(columns=[*grid.columns, *new_columns]).set_index("Border")
    for row, row_columns in zip(corrections.itertuples(), columns):
        grid.loc[row.border, row_columns] = [row.direction_1, row.direction_2]
    logger.info(
        "Applied %d reference grid corrections for %d: %s",
        len(corrections),
        horizon,
        ", ".join(corrections["border"] + " " + corrections["column"]),
    )
    return grid.reset_index()


def read_reference_grid_sheet(
    grid_fn: str, horizon: int, corrections_fn: str | None = None
) -> pd.DataFrame:
    """
    Read in the sheet `Year_{horizon}` of the electricity reference workbook, with the
    model's node names and the grid corrections applied.

    Parameters
    ----------
    grid_fn : str
        Path to the TYNDP 2026 electricity reference grid workbook.
    horizon : int
        Planning horizon, selecting the sheet `Year_{horizon}`.
    corrections_fn : str, optional
        Path to the reference grid corrections, see `apply_reference_grid_corrections`.

    Returns
    -------
    pd.DataFrame
        Sheet with the column `Border` and the capacity columns of the workbook.
    """
    grid = pd.read_excel(grid_fn, sheet_name=f"Year_{horizon}")
    grid["Border"] = format_bz_names(grid["Border"])
    if corrections_fn is not None:
        grid = apply_reference_grid_corrections(grid, corrections_fn, horizon)
    return grid


def read_reference_grid(
    grid_fn: str, horizon: int, corrections_fn: str | None = None
) -> pd.DataFrame:
    """
    Read the TYNDP 2026 electricity reference grid of a planning horizon per direction.

    Parameters
    ----------
    grid_fn : str
        Path to the TYNDP 2026 electricity reference grid workbook.
    horizon : int
        Planning horizon, selecting the sheet `Year_{horizon}`.
    corrections_fn : str, optional
        Path to the reference grid corrections, see `apply_reference_grid_corrections`.

    Returns
    -------
    pd.DataFrame
        Table indexed by link ID (`{bus0}-{bus1}-DC`, one per direction) with the 2025
        capacity (`ntc25`), the total of the year (`total`) and one column per project
        (int ID) with its capacity.
    """
    grid = read_reference_grid_sheet(grid_fn, horizon, corrections_fn)
    project_ids = grid.columns[grid.columns.str.fullmatch(r"P\d+_d")].str[1:-2]
    value_columns = GRID_VALUE_COLUMNS | {
        int(t): (f"P{t}_d", f"P{t}_in") for t in project_ids
    }
    grid = extract_grid_data_tyndp(
        grid, idx_suffix="DC", idx_separator="-", value_columns=value_columns
    )
    return grid.drop(columns=["bus0", "bus1"]).fillna(0).rename_axis("link_id")


def get_projects_in_reference_grid(grid: pd.DataFrame) -> pd.Index:
    """
    Return the IDs of the projects in the reference grid (capacity > 0 on any link).
    """
    projects = grid.drop(columns=["ntc25", "total"])
    return projects.columns[projects.gt(0).any()]


def get_capacity_to_remove(grid: pd.DataFrame, project_id: int) -> pd.Series:
    """
    Get the capacity to remove for a TOOT project, per link and direction.

    This is the capacity of the project in the CBA reference grid, but never more than
    the grid adds on top of the 2025 capacity of the link (`total - ntc25`).

    Parameters
    ----------
    grid : pd.DataFrame
        CBA reference grid of the planning horizon, see `read_reference_grid`.
    project_id : int
        Project in the CBA reference grid.

    Returns
    -------
    pd.Series
        Capacity to remove (MW) per link ID (`{bus0}-{bus1}-DC`, one per direction).
    """
    in_grid = grid[project_id]
    in_grid = in_grid[in_grid > 0]
    added_over_ntc25 = (grid["total"] - grid["ntc25"]).clip(lower=0).loc[in_grid.index]
    capacity_to_remove = in_grid.clip(upper=added_over_ntc25)
    for link_id in in_grid.index[in_grid > capacity_to_remove]:
        logger.warning(
            "TOOT for project %s: the reference grid gives it %.0f MW on %s, but the total "
            "of this link is only %.0f MW above the 2025 capacity, so only %.0f MW are removed.",
            project_id,
            in_grid[link_id],
            link_id,
            capacity_to_remove[link_id],
            capacity_to_remove[link_id],
        )
    return capacity_to_remove


def select_model_value(df: pd.DataFrame, indicator: str) -> float | None:
    """Pick a representative model value for a given indicator."""
    model = df[(df["source"] == MODEL_SOURCE) & (df["indicator"] == indicator)]
    if model.empty:
        return None

    for subindex in CENTRAL_SUBINDICES:
        subset = model[model["subindex"].fillna("") == subindex]
        if not subset.empty:
            return subset["value"].mean()

    return model["value"].mean()


def select_value_by_subindex(
    df: pd.DataFrame, indicator: str, source: str, subindex: str
) -> float | None:
    """Return the mean value for a given indicator/subindex/source."""
    subset = df[
        (df["source"] == source)
        & (df["indicator"] == indicator)
        & (df["subindex"] == subindex)
    ]
    if subset.empty:
        return None
    return float(subset["value"].mean())


def benchmark_range(
    df: pd.DataFrame,
    indicator: str,
    source: str = REFERENCE_SOURCE,
    planning_horizon: int | None = None,
) -> tuple[float, float, float] | None:
    """
    Return (min, mean, max) range for a benchmark indicator.

    Parameters
    ----------
    df : pd.DataFrame
        DataFrame containing benchmark indicator data.
    indicator : str
        Indicator key.
    source : str, optional
        Data source label to filter on. Default is `REFERENCE_SOURCE`.
    planning_horizon : int, optional
        Planning horizon to filter on. Default is all planning horizons in `df`.

    Returns
    -------
    tuple[float, float, float] or None
        (min, mean, max) values for the indicator, or None if no data.
    """
    mask = (df["source"] == source) & (df["indicator"] == indicator)
    if planning_horizon is not None:
        mask &= df["planning_horizon"] == planning_horizon
    benchmark = df[mask].copy()
    benchmark.subindex = benchmark.subindex.fillna("explicit")
    if benchmark.empty:
        return None

    if indicator == "B2a_societal_cost_variation":
        benchmark = benchmark[benchmark["subindex"].isin(["low", "central", "high"])]
    else:
        benchmark = benchmark[
            benchmark["subindex"].isin(["min", "mean", "max", "explicit"])
        ]

    benchmark = benchmark.assign(
        subindex=benchmark["subindex"].replace({"explicit": "mean"})
    )
    pivot = benchmark.pivot_table(
        index="project_id", columns="subindex", values="value", aggfunc="mean"
    )
    if pivot.empty:
        return None

    mean = pivot.get("mean")
    if mean is None:
        if "min" in pivot.columns:
            mean = pivot["min"]
        elif "max" in pivot.columns:
            mean = pivot["max"]
    if mean is None or mean.empty:
        return None

    mean_val = float(mean.iloc[0])
    min_val = float(pivot.get("min", mean).iloc[0])
    max_val = float(pivot.get("max", mean).iloc[0])
    return min_val, mean_val, max_val
