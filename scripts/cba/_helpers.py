# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT

import fnmatch
import random
import re
from pathlib import Path
from typing import Literal

import pandas as pd
import pypsa

from scripts.add_electricity import calculate_annuity
from scripts.sb._helpers import MODEL_SOURCE

# Source label of the reference CBA indicators
REFERENCE_SOURCE = "TYNDP 2024"

# Planning horizons with reference CBA values; other horizons use the 2040 values
REFERENCE_HORIZONS = [2030, 2040]

# Subindices holding the representative value of an indicator, empty for most Open-TYNDP indicators
CENTRAL_SUBINDICES = ["mean", "central", "explicit", ""]

# Climate year label of the Open-TYNDP indicators weighted over the climate years of a collection scenario
WEIGHTED_CYEAR = "weighted-average"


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

    Parameters
    ----------
    project : pd.Series
        Row from storage_projects with columns p_nom_discharge, p_nom_charge,
        e_nom_gwh, roundtrip_efficiency, capex_meur, opex_meur_per_year, and
        operational lifetime in years under "lifetime_years".
    discount_rate : float
        Discount rate used to annualize the project's CAPEX.

    Returns
    -------
    dict
        Dictionary with keys p_nom_discharge, p_nom_charge, e_nom,
        efficiency, and capital_cost_per_mwh.
    """
    annuity = calculate_annuity(project["lifetime_years"], discount_rate)
    annualized_capex = project["capex_meur"] * 1e6 * annuity
    annual_opex = project["opex_meur_per_year"] * 1e6
    annualized_cost = annualized_capex + annual_opex

    p_nom_discharge = float(project["p_nom_discharge"])
    p_nom_charge = float(project["p_nom_charge"])
    e_nom = float(project["e_nom_gwh"]) * 1e3  # GWh -> MWh

    capital_cost_per_mwh = annualized_cost / e_nom if e_nom > 0 else 0.0

    efficiency = project["roundtrip_efficiency"] ** 0.5

    return dict(
        p_nom_discharge=p_nom_discharge,
        p_nom_charge=p_nom_charge,
        e_nom=e_nom,
        efficiency=efficiency,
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


def select_weighted_cyear(df: pd.DataFrame) -> pd.DataFrame:
    """
    Keep the Open-TYNDP indicators weighted over the climate years of a collection scenario.

    Parameters
    ----------
    df : pd.DataFrame
        Indicators of both sources in long format.

    Returns
    -------
    pd.DataFrame
        For a collection scenario, the weighted Open-TYNDP indicators and the reference
        indicators once instead of once per climate year. Otherwise `df` unchanged.
    """
    is_weighted = df.cyear.astype(str) == WEIGHTED_CYEAR
    if not is_weighted.any():
        return df
    is_model = df.source == MODEL_SOURCE
    reference = df[~is_model].drop(columns=["cyear", "cyear_weight"]).drop_duplicates()
    return pd.concat([df[is_model & is_weighted], reference], ignore_index=True)
