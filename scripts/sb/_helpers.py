# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT
import logging
import socket
from bisect import bisect_right
from collections.abc import Callable
from functools import lru_cache
from pathlib import Path

import git
import pandas as pd
import pypsa
from matplotlib import pyplot as plt

from scripts._helpers import get_snapshots

logger = logging.getLogger(__name__)

# Source label of the Open-TYNDP results in the benchmarks
MODEL_SOURCE = "Open-TYNDP"

SCENARIO_DICT = {
    r"National Trends\s*\+": "NT",
    r"NT\s*\+": "NT",
    "National Trends": "NT",
}
ENERGY_UNITS = {"TWh", "GWh", "MWh", "kWh", "TJ"}
POWER_UNITS = {"GW", "MW", "kW"}
PRICE_UNITS = {"EUR/MWh", "EUR/MWh_e", "EUR/MWh_H2"}

# Map raw TYNDP bidding zone names to Open-TYNDP names
BZ_NAME_ALIASES = {"UK-N": "UKNI"}
BZ_COUNTRY_CODES = {"UK": "GB"}

# Weather scenarios that contain data in the TYNDP 2026 data,
# per planning horizon.
AVAILABLE_WSCENARIOS = {
    2030: [3, 21, 29],
    2035: [32, 37, 59],
    2040: [65, 71, 77],
    2050: [91, 92, 106],
}

# List of sheets from TYNDP Dashboards (market model outputs)
ELECTRICITY_SHEETS = ["E-Market", "Prosumer", "Offshore"]
H2_SHEETS = ["H2 Zone 1", "H2 Zone 2"]
HEAT_SHEETS = ["Heat CH4", "Heat H2"]
EXCHANGES_SHEET = "Exchanges"
CAPACITY_SHEET = "Installed Capacity"
# Header rows of the timeseries sheets and the yearly aggregates in their first rows
NROWS_HEADER = 9
STATS = ["min", "max", "avg", "sum"]


def make_index(
    c, cname0="bus0", cname1="bus1", prefix="", connector="->", suffix="", separator=" "
):
    idx = [prefix, c[cname0], connector, c[cname1], suffix]
    idx = [i for i in idx if i]
    return separator.join(idx)


def format_bz_names(
    obj: str | pd.Series | pd.DataFrame, reverse: bool = False
) -> str | pd.Series | pd.DataFrame:
    """
    Convert between TYNDP and Open-TYNDP bidding zone / node name conventions.

    Rewrites the "UK" country code to "GB" and the raw "UK-N" sub-zone code to
    "GBNI". With ``reverse=True``, country codes are mapped back ("GB" to "UK").
    Works both on a single string and, element-wise, on a pandas Series/DataFrame.

    Parameters
    ----------
    obj : str | pd.Series | pd.DataFrame
        Bidding zone / node name(s) to format.
    reverse : bool, default False
        Map Open-TYNDP names back to raw TYNDP country codes.

    Returns
    -------
    str | pd.Series | pd.DataFrame
        Formatted name(s).
    """
    replacements = (
        {v: k for k, v in BZ_COUNTRY_CODES.items()}
        if reverse
        else BZ_NAME_ALIASES | BZ_COUNTRY_CODES
    )
    for old, new in replacements.items():
        if isinstance(obj, str):
            obj = obj.replace(old, new)
        else:
            obj = obj.replace(old, new, regex=True)
    return obj


def extract_grid_data_tyndp(
    links,
    replace_dict: dict = {},
    expand_from_index: bool = True,
    idx_prefix: str = "",
    idx_connector: str = "",
    idx_suffix: str = "",
    idx_separator: str = " ",
    value_columns: dict = {"p_nom": ("Summary Direction 1", "Summary Direction 2")},
):
    """
    Extract TYNDP reference grid data from the raw input table.

    Parameters
    ----------
    links : pd.DataFrame
        DataFrame with raw links to extract grid information from.
    replace_dict : dict
        Dictionary with region names to replace.
    expand_from_index : bool
        Whether to expand the bus0 and bus1 from index or directly use the columns.
    idx_prefix : str, optional
        Prefix to prepend to generated indices.
    idx_connector : str, optional
        Separator string between bus0 and bus1 in generated indices (e.g., "->", "-").
    idx_suffix : str, optional
        Suffix to append to generated indices.
    idx_separator : str, optional
        String used to join index components (prefix, bus0, connector, bus1, suffix).
    value_columns : dict, optional
        Output column mapped to its input columns for direction bus0 -> bus1 and bus1 -> bus0.

    Returns
    -------
    pd.DataFrame
        Links per direction, with `bus0`, `bus1` and one column per key of `value_columns`.
    """

    if expand_from_index:
        links.loc[:, "Border"] = links["Border"].replace(replace_dict, regex=True)
        links = pd.concat(
            [
                links,
                links.Border.str.split("-", expand=True).set_axis(
                    ["bus0", "bus1"], axis=1
                ),
            ],
            axis=1,
        )
    elif "bus0" in links.columns and "bus1" in links.columns:
        links.loc[:, ["bus0", "bus1"]] = links[["bus0", "bus1"]].replace(
            replace_dict, regex=True
        )
    else:
        raise KeyError(
            f"Columns 'bus0' and 'bus1' must be present in the input DataFrame. Available columns: {list(links.columns)}"
        )

    # Create forward and reverse direction dataframes
    columns = ["bus0", "bus1", *value_columns]
    forward, reverse = zip(*value_columns.values())
    forward_links = links[["bus0", "bus1", *forward]].set_axis(columns, axis=1)
    reverse_links = links[["bus1", "bus0", *reverse]].set_axis(columns, axis=1)

    # Combine into unidirectional links and return
    links = pd.concat([forward_links, reverse_links])

    links.index = links.apply(
        make_index,
        axis=1,
        prefix=idx_prefix,
        connector=idx_connector,
        suffix=idx_suffix,
        separator=idx_separator,
    )

    return links


def safe_planning_horizon(
    year: int | str,
    available_years: list[int] = [2030, 2040, 2050],
    source: str = "TYNDP",
    verbose: bool = True,
) -> int:
    """
    Checks and adjusts whether a given planning_horizon is in the available years of a given data source. If not, it
    falls back to the previous available year.

    Parameters
    ----------
    year : int
        Planning horizon year which will be checked and possibly adjusted to previous available year.
    available_years : list[int], optional
        List of available years. Default is [2030, 2040, 2050].
    source : str, optional
        Source of the data for which availability will be checked. For logging purpose only. Default is "TYNDP".
    verbose : bool, optional
        Whether to activate verbose logging. Default is True.

    Returns
    -------
    year_new : int
        Safe planning_horizon adjusted for available years.
    """

    if not available_years:
        raise ValueError(
            "No `available_years` provided. Expected a non-empty list of years."
        )
    if not isinstance(year, int):
        year = int(year)
    if year not in available_years:
        year_new = available_years[
            bisect_right(sorted(available_years), year, lo=1) - 1
        ]
        if verbose:
            logger.warning(
                f"{source} data unavailable for planning horizon {year}. Falling back to previous available year {year_new}."
            )
    else:
        year_new = year

    return year_new


def map_tyndp_carrier_names(
    df: pd.DataFrame,
    carrier_mapping_fn: str,
    on_columns: list[str],
    drop_on_columns=False,
):
    """
    Map external carriers to available tyndp_carrier names based on an input mapping. Optionally drop merged on columns.

    Parameters
    ----------
    df : pd.DataFrame
        DataFrame with external carriers to map
    carrier_mapping_fn : str
        Path to file with mapping from external carriers to available tyndp_carrier names.
    on_columns : list[str]
        Columns to merge on between the external carriers and tyndp_carriers.
    drop_on_columns : bool, optional
        Whether to drop merge columns and rename `open_tyndp_carrier` and `open_tyndp_index` to `carrier`
        and `index_carrier`. Default is False.

    Returns
    -------
    pd.DataFrame
        Input DataFrame with external carriers mapped to available tyndp_carriers and index_carriers.
    """

    # Read TYNDP carrier mapping
    carrier_mapping = (
        pd.read_csv(carrier_mapping_fn)[
            on_columns + ["open_tyndp_carrier", "open_tyndp_index", "open_tyndp_type"]
        ]
    ).dropna()

    # Map the carriers
    df = df.merge(carrier_mapping, on=on_columns, how="left")

    # DSR price bands are too diverse for a robust external mapping. Instead, we
    # will combine the carrier and type information.
    if "pemmdb_carrier" in on_columns:
        dsr = df["pemmdb_carrier"] == "DSR"

        if dsr.any():
            df.loc[dsr, "open_tyndp_carrier"] = "dsr"
            df.loc[dsr, "open_tyndp_index"] = "dsr-" + df.loc[
                dsr, "pemmdb_type"
            ].str.lower().str.replace(" ", "-")

    if not drop_on_columns:
        return df

    # Otherwise drop merge columns and rename to new "carrier" and "index_carrier" column
    df = df.drop(on_columns, axis="columns").rename(
        columns={
            "open_tyndp_carrier": "carrier",
            "open_tyndp_index": "index_carrier",
        }
    )

    # Move "carrier" and "index_carrier" to the front
    cols = ["carrier", "index_carrier"] + [
        col for col in df.columns if col not in ["carrier", "index_carrier"]
    ]

    return df[cols]


@lru_cache
def get_version(hash_len: int = 9) -> str:
    """
    Create a version identifier from git repository state.

    Returns a version string based on the latest reachable tag and current commit:
    - If HEAD is exactly at a tag: returns the tag name (e.g., "v1.2.3")
    - If HEAD is beyond a tag: returns "tag+g{hash}" (e.g., "v1.2.3+g1a2b3c4d")
    - If no tags found: returns just the commit hash (e.g., "1a2b3c4d5")

    Parameters
    ----------
    hash_len : int, optional
        Number of characters to use from the commit hash. Default is 9.

    Returns
    -------
    str
        Version string derived from the git repository state.
    """
    try:
        repo = git.Repo(search_parent_directories=True)
        tags = sorted(
            repo.tags, key=lambda t: t.commit.committed_datetime, reverse=True
        )
        last_tag = None
        for tag in tags:
            if repo.is_ancestor(tag.commit, repo.head.commit):
                last_tag = tag
                break
        if last_tag and last_tag.commit == repo.head.commit:
            return f"{last_tag}"
        elif last_tag:
            return f"{last_tag}+g{repo.head.commit.hexsha[:hash_len]}"
        else:
            return repo.head.commit.hexsha[:hash_len]

    except Exception as e:
        logger.warning(f"Failed to determine version from git repository: {e}")
        return "unknown"


def add_metadata(
    fig: plt.Figure,
    ax: plt.Axes | None = None,
    model_col: str = "",
    rfc_source: str = "",
    rfc_cols: list[str] = [],
    note: list[str] = [],
) -> None:
    """
    Add a version tag, and optionally reference-source/note text, to a figure.

    The version tag is always added. The reference-source line is added only
    when both `model_col` and `rfc_source` are given; the note is added only
    when `note` is given.

    Parameters
    ----------
    fig : plt.Figure
        Figure to annotate.
    ax : plt.Axes, optional
        Axes used to host the text artists. Default is None, in which case the
        text is added directly to the figure.
    model_col : str, optional
        Column name for model values, used in the reference-source text.
        Default is "".
    rfc_source : str, optional
        Reference source label, used in the reference-source text. Default is
        "".
    rfc_cols : list[str], optional
        Additional reference source column names shown for comparison.
        Default is [].
    note : list[str], optional
        Additional notes, each shown on its own line after a "Note: " prefix.
        Default is [].
    """
    host = ax if ax is not None else fig

    # Version
    version = get_version()
    fig.draw_without_rendering()
    bbox_fig = fig.get_tightbbox(fig.canvas.get_renderer())
    fig_width_inches, fig_height_inches = fig.get_size_inches()
    x0_fig = (
        bbox_fig.x0 / fig_width_inches
    )  # Convert bbox coordinates from inches to figure coordinates
    x1_fig = (
        bbox_fig.x1 / fig_width_inches
    )  # Convert bbox coordinates from inches to figure coordinates
    y0_fig = bbox_fig.y0 / fig_height_inches

    host.text(
        x1_fig,
        y0_fig - 0.05,
        f"version: {version}",
        transform=fig.transFigure,
        ha="right",
        va="bottom",
        fontsize=8,
        alpha=0.7,
    )

    # Reference source
    if model_col != "" and rfc_source != "":
        additional_sources = (
            "" if len(rfc_cols) <= 1 else " Other sources shown for comparison."
        )
        host.text(
            x0_fig,
            y0_fig - 0.05,
            f"Model outputs ({model_col}) benchmarked against {rfc_source}.{additional_sources}",
            transform=fig.transFigure,
            ha="left",
            va="bottom",
            fontsize=8,
            alpha=0.7,
        )

    # Notes
    if note:
        host.text(
            x0_fig,
            y0_fig - 0.07,
            "Note: " + "\n".join(note),
            transform=fig.transFigure,
            ha="left",
            va="top",
            fontsize=8,
            alpha=0.7,
        )


def price_load_table(loads: pd.Series, table: str, carrier: str) -> pd.DataFrame:
    """
    Return the loads per bus that weight the prices of ``table`` as table ``{table}_load``.

    Parameters
    ----------
    loads : pd.Series
        Load in MWh per bus of the price table, zero for buses without load.
    table : str
        Name of the price table.
    carrier : str
        Benchmark carrier of the price table.

    Returns
    -------
    pd.DataFrame
        Loads in long format with columns [bus, value, carrier, table, unit],
        including their sum as bus "Pan-EU".
    """
    return (
        pd.concat([loads, pd.Series({"Pan-EU": loads.sum()})])
        .rename_axis("bus")
        .reset_index(name="value")
        .assign(carrier=carrier, table=f"{table}_load", unit="MWh")
    )


def convert_units(
    df: pd.DataFrame,
    unit_col: str = "unit",
    value_col: str = "value",
    invert: bool = False,
) -> pd.DataFrame:
    """
    Convert values to standardized units based on unit type.

    Energy values are converted to MWh, power values to MW:
    - Energy units (TWh, GWh, MWh, kWh, TJ) → MWh
    - Power units (GW, MW, kW) → MW

    When invert=False (default):
        - Values are converted from unit_col units to standard units (MWh/MW)
        - The "unit" column is updated to reflect the standardized unit

    When invert=True:
        - Values are converted from standard units (MWh/MW) back to unit_col units
        - The "unit" column is NOT modified
        - Useful for reverting previously standardized data

    Parameters
    ----------
    df : pd.DataFrame
        Long-format DataFrame containing values to convert.
    unit_col : str, default "unit"
        Name of the column containing the unit information.
        When invert=False: contains source units to convert from.
        When invert=True: contains target units to convert to.
    value_col : str, default "value"
        Name of the column containing values to convert.
    invert : bool, default False
        If False, convert to standard units and update "unit" column.
        If True, convert from standard units using inverse factors without modifying "unit" column.

    Returns
    -------
    pd.DataFrame
        DataFrame with converted values.
    """
    df = df.copy()

    unit_conversion = {
        "TWh": 1000000,
        "GWh": 1000,
        "MWh": 1,
        "TJ": 1000 / 3.6,
        "GW": 1000,
        "MW": 1,
        "kW": 0.001,
    }

    if invert:
        # Inverse conversion factor to revert unit
        unit_conversion = {k: 1 / v for k, v in unit_conversion.items()}

    # Convert values using conversion factors
    conversion_factors = df[unit_col].map(unit_conversion)
    df[value_col] = pd.to_numeric(df[value_col], errors="coerce") * conversion_factors

    # Update unit column
    if not invert:
        df["unit"] = df[unit_col].apply(
            lambda x: "MWh" if x in ENERGY_UNITS else "MW" if x in POWER_UNITS else x
        )

    return df


def check_wscenario(wscenario: int) -> int:
    """
    Check if the weather scenario is valid for the TYNDP data.

    Parameters
    ----------
    wscenario : int
        Weather scenario to validate.

    Returns
    -------
    int
        Valid weather scenario, falling back to 2009 if the input is not available.
    """

    if wscenario not in [1995, 2008, 2009]:
        logger.warning(
            f"Snapshot year {wscenario} doesn't match available TYNDP data. Falling back to 2009."
        )
        wscenario = 2009

    return wscenario


def get_tyndp_conventional_thermals(
    mapping: pd.DataFrame,
    tyndp_conventional_carriers: list[str],
    group_conventionals: bool,
    include_h2_fuel_cell: bool,
    include_h2_turbine: bool,
) -> tuple[dict[str, str], list[str]]:
    """
    Get list of TYNDP conventional thermal generation technologies.

    Parameters
    ----------
    mapping : pd.DataFrame
        TYNDP conventional carrier mapping (grouped or ungrouped).
    tyndp_conventional_carriers : list[str]
        TYNDP conventional carriers.
    group_conventionals : bool
        Whether to group conventional thermal technologies.
    include_h2_fuel_cell : bool
        Whether to include hydrogen fuel cell technology.
    include_h2_turbine : bool
        Whether to include hydrogen turbine technology.

    Returns
    -------
    tuple[dict[str, str], list[str]]
        Dictionary with conventional mapping and list of conventional thermal technology names.
    """

    # Filter mapping for conventional carriers while setting oil as common fuel for oil technologies
    mapping = (
        mapping[["open_tyndp_carrier", "open_tyndp_type", "pypsa_eur_carrier"]]
        .query("open_tyndp_carrier in @tyndp_conventional_carriers")
        .loc[lambda df: df.index.notna()]
        .replace(
            {"open_tyndp_carrier": ["oil-light", "oil-heavy", "oil-shale"]}, "oil"
        )  # TODO To remove once the three carriers have been implemented
    )

    if group_conventionals:
        mapping = mapping.groupby("open_tyndp_type").first()

    conventional_dict = mapping.open_tyndp_carrier.to_dict()
    conventional_thermals = list(conventional_dict)

    if include_h2_fuel_cell:
        conventional_thermals.append("h2-fuel-cell")
    if include_h2_turbine:
        conventional_thermals.extend(
            ["h2-ccgt", "h2-ocgt", "other-non-res-h2-ccgt", "other-non-res-h2-ocgt"]
        )

    return conventional_dict, conventional_thermals


def interpolate_demand(
    available_years: list[int],
    planning_horizon: int,
    load_single_year_func: Callable,
    **load_kwargs,
) -> pd.DataFrame | pd.Series:
    """
    Interpolate demand between available years.

    Parameters
    ----------
    available_years : list[int]
        Sorted list of years for which data is available.
    planning_horizon : int
        Planning year to interpolate demand for.
    load_single_year_func : Callable
        Function to load data for a single planning year.
    **load_kwargs
        Keyword arguments to pass to load_single_year_func. Must include 'planning_horizon'
        as a parameter key, which will be overridden with interpolation boundary years.

    Returns
    -------
    pd.DataFrame | pd.Series
        Interpolated demand data.
    """
    # Currently, only interpolation is implemented, not extrapolation
    idx = bisect_right(available_years, planning_horizon)
    if idx == 0:
        # Planning horizon is before all available years
        logger.warning(
            f"Year {planning_horizon} is before the first available year {available_years[0]}. "
            f"Falling back to first available year."
        )
        year_lower = year_upper = available_years[0]
    elif idx == len(available_years):
        # Planning horizon is after all available years
        logger.warning(
            f"Year {planning_horizon} is after the latest available year {available_years[-1]}. "
            f"Falling back to latest available year."
        )
        year_lower = year_upper = available_years[-1]
    else:
        year_lower = available_years[idx - 1]
        year_upper = available_years[idx]

    logger.debug(f"Interpolating {planning_horizon} from {year_lower} and {year_upper}")

    kwargs_lower = {**load_kwargs, "planning_horizon": year_lower}
    kwargs_upper = {**load_kwargs, "planning_horizon": year_upper}

    df_lower = load_single_year_func(**kwargs_lower)
    df_upper = load_single_year_func(**kwargs_upper)

    # Check if data was loaded successfully
    if df_lower.empty and df_upper.empty:
        logger.error("Both years failed to load")
        return pd.DataFrame()
    elif df_lower.empty:
        logger.warning(
            f"Year {year_lower} failed to load. Filling with zeros for interpolation."
        )
        df_lower = pd.DataFrame(0, index=df_upper.index, columns=df_upper.columns)
    elif df_upper.empty:
        logger.warning(
            f"Year {year_upper} failed to load. Using data from lower year for interpolation."
        )
        df_upper = df_lower

    if year_upper == year_lower:
        return df_lower

    # Handle column mismatches for DataFrames (only relevant for DataFrame, not Series)
    if isinstance(df_lower, pd.DataFrame) and isinstance(df_upper, pd.DataFrame):
        missing_in_lower = df_upper.columns.difference(df_lower.columns)
        missing_in_upper = df_lower.columns.difference(df_upper.columns)

        if len(missing_in_lower) > 0 or len(missing_in_upper) > 0:
            logger.warning(
                f"Column mismatch between {year_lower} and {year_upper}. "
                f"Missing columns filled with zeros. "
                f"Missing in {year_lower}: {list(missing_in_lower)}, "
                f"Missing in {year_upper}: {list(missing_in_upper)}"
            )
        df_lower_aligned, df_upper_aligned = df_lower.align(
            df_upper, join="outer", axis=1, fill_value=0
        )
    else:
        # For Series, just align
        df_lower_aligned, df_upper_aligned = df_lower.align(
            df_upper, join="outer", fill_value=0
        )

    # Perform linear interpolation
    weight = (planning_horizon - year_lower) / (year_upper - year_lower)
    result = df_lower_aligned * (1 - weight) + df_upper_aligned * weight

    return result


def find_free_port(start_port: int = 8050, max_attempts: int = 50) -> int:
    """
    Find the first available port starting from start_port.

    Parameters
    ----------
    start_port : int, optional
        Port number to begin scanning from. Default is 8050.
    max_attempts : int, optional
        Maximum number of ports to check before raising an error. Default is 50.

    Returns
    -------
    int
        First available port number in the scanned range.
    """
    for port in range(start_port, start_port + max_attempts):
        try:
            with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
                s.bind(("127.0.0.1", port))
                return port
        except OSError:
            continue
    raise RuntimeError(
        f"Could not find free port in range {start_port}-{start_port + max_attempts}"
    )


def remove_zero_capacity_non_extendable(
    n, carriers, component_types={"Generator", "Link"}
):
    """
    Remove non-expandable assets with no capacity for the given carriers and component types.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    carriers : list[str]
        Carriers to filter for.
    component_types : set[str]
        Component types to iterate over, e.g. {"Generator", "Link"}.

    Returns
    -------
    None
        Modifies the network object in-place.
    """
    for c in n.components[component_types]:
        attr = "e" if c.name == "Store" else "p"
        idx = c.static.loc[
            (c.static["carrier"].isin(carriers))
            & (~c.static[f"{attr}_nom_extendable"])
            & (c.static[f"{attr}_nom"] == 0)
        ].index
        n.remove(c.name, idx)


def remove_disconnected_storage_buses(
    n: "pypsa.Network",
    carriers: list[str],
) -> None:
    """
    Remove storage buses whose carrier is in *carriers* but that no longer
    have a Store connected to them as well as any generators connected to those buses.

    Parameters
    ----------
    n : pypsa.Network
        The network to modify in place.
    carriers : list[str]
        Bus carriers to check (e.g. ``["hydro-phs", "hydro-phs-pure"]``).
    """
    remaining_stores = n.stores[n.stores.carrier.isin(carriers)].bus.unique()
    idx = n.buses.loc[
        n.buses.carrier.isin(carriers) & ~n.buses.index.isin(remaining_stores)
    ].index
    gen_i = n.generators.index[n.generators.bus.isin(idx)]
    if not gen_i.empty:
        logger.info(
            f"Removing generators attached to disconnected storage buses: {gen_i.tolist()}"
        )
    n.remove("Generator", gen_i)
    n.remove("Bus", idx)


def _add_new_profiles_to_existing(
    component_t: dict,
    attr: str,
    new_profiles: pd.DataFrame,
) -> None:
    """
    Safely add new time series data to a PyPSA network component.

    Parameters
    ----------
    component_t : dict
        The time-varying PyPSA component (e.g., n.generators_t).
    attr : str
        The attribute name (e.g., 'p_max_pu', 'inflow').
    new_profiles : pd.DataFrame
        New data to concatenate.
    """
    if new_profiles.empty:
        return

    existing = component_t[attr]
    index_name = existing.index.name

    component_t[attr] = pd.concat([existing, new_profiles], axis=1)
    component_t[attr].index.name = index_name


def align_demand_to_snapshots(
    demand: pd.DataFrame, snapshots: pd.DatetimeIndex, format: str = None
) -> pd.DataFrame:
    """
    Convert demand index to DatetimeIndex, adjust year to match snapshots, and reindex to snapshots.

    Parameters
    ----------
    demand : pd.DataFrame
        Demand time series with a datetime-compatible index.
    snapshots : pd.DatetimeIndex
        Target snapshot index to align demand to.
    format : str, optional
        Datetime format string for parsing the demand index. Default is None.

    Returns
    -------
    pd.DataFrame
        Demand data reindexed to the provided snapshots.
    """

    demand.index = pd.to_datetime(demand.index, format=format)
    target_year = snapshots[0].year
    demand.index = demand.index.map(lambda x: x.replace(year=target_year))

    return demand.reindex(snapshots)


def get_tyndp_week(index: pd.DatetimeIndex) -> pd.Index:
    """
    Map timestamps to TYNDP calendar weeks.

    Week `w` spans days `7 * (w - 1) + 1` to `7 * w` of the year, so week 53
    holds the last day (or two days in a leap year).

    Parameters
    ----------
    index : pd.DatetimeIndex
        Timestamps to map.

    Returns
    -------
    pd.Index
        Week numbers from 1 to 53, aligned with `index`.
    """
    return pd.Index((index.dayofyear - 1) // 7 + 1, name="week")


def map_tyndp_to_snapshots(
    data: pd.DataFrame | pd.Series, sns: pd.DatetimeIndex
) -> pd.DataFrame | pd.Series:
    """
    Map weekly or daily TYNDP data to hourly snapshots.

    Parameters
    ----------
    data : pd.DataFrame | pd.Series
        TYNDP data indexed by `WEEK` (1 to 53) or `DAY` (365 days from 1 January).
    sns : pd.DatetimeIndex
        Hourly snapshots within one year.

    Returns
    -------
    pd.DataFrame | pd.Series
        Data indexed by `sns`, constant over each week or day.

    Raises
    ------
    ValueError
        If `data` is indexed neither by `WEEK` nor by `DAY`.
    """
    if data.index.name == "WEEK":
        return data.reindex(get_tyndp_week(sns)).set_axis(sns)
    if data.index.name != "DAY":
        raise ValueError(f"Unexpected TYNDP index name '{data.index.name}'.")
    year = sns[0].year
    period = {"start": f"{year}-01-01", "end": f"{year + 1}-01-01", "inclusive": "left"}
    days = get_snapshots(period, drop_leap_day=True, freq="D")
    return data.set_axis(days).reindex(sns, method="ffill")


def get_tyndp_hydro_fn(
    hydro_dir: str | Path,
    kind: str,
    node: str,
    tech: str,
    planning_horizon: int,
) -> Path:
    """
    Build the path of a TYNDP hydro inflows or constraints file.

    Parameters
    ----------
    hydro_dir : str | Path
        Root directory of the TYNDP hydro data.
    kind : str
        Data kind, `Inflows` or `Constraints`.
    node : str
        Open-TYNDP bidding zone name, or a glob pattern.
    tech : str
        PECD hydro technology code, or a glob pattern.
    planning_horizon : int
        Planning horizon of the data.

    Returns
    -------
    Path
        Path of the file.
    """
    zone = format_bz_names(node, reverse=True)
    return Path(
        hydro_dir,
        f"Hydro {kind}",
        str(planning_horizon),
        f"{zone}_Hydro_{kind}_{tech}_{planning_horizon}.csv",
    )


def load_hydro_tech_map(fn: str | Path) -> pd.Series:
    """
    Load the mapping of PECD hydro technology codes to Open-TYNDP carriers.

    Parameters
    ----------
    fn : str | Path
        Path to the TYNDP technology map.

    Returns
    -------
    pd.Series
        Open-TYNDP carriers indexed by PECD hydro technology code.
    """
    return (
        pd.read_csv(fn)[["pecd_hydro_inflows", "open_tyndp_carrier"]]
        .dropna()
        .drop_duplicates()
        .set_index("pecd_hydro_inflows")
        .open_tyndp_carrier
    )


def check_snapshot_year(
    year: int, drop_leap_day: bool, data_type: str = "demand"
) -> None:
    """
    Ensure a leap `year` doesn't leave 29 February in `snapshots`.

    TYNDP 2026 time series always span 365 days, so data built directly
    against a leap `year` would be missing that day. Therefore,
    `drop_leap_day` needs to be enabled to strip February 29th from `snapshots`.

    Parameters
    ----------
    year : int
        Snapshot year.
    drop_leap_day : bool
        Whether 29 February is dropped from `snapshots`.
    data_type : str
        Name of the checked TYNDP data, used in the error message.

    Raises
    ------
    ValueError
        If `year` is a leap year and `drop_leap_day` is False.
    """
    is_leap_year = pd.Timestamp(year=year, month=1, day=1).is_leap_year
    if is_leap_year and not drop_leap_day:
        raise ValueError(
            f"Snapshot year {year} is a leap year but `enable.drop_leap_day` "
            f"is disabled. TYNDP 2026 {data_type} data always spans 365 days (no "
            "29 February). Enable `enable.drop_leap_day` or configure a "
            "non-leap `snapshots` year."
        )


def normalize_direction(
    df: pd.DataFrame, cols: list[str], connector: str = "-"
) -> pd.DataFrame:
    """
    Normalize link direction so bus0 is always alphabetically before bus1.

    Parameters
    ----------
    df : pd.DataFrame
        Input data with "bus0" and "bus1" columns.
    cols : list[str]
        Names of flow columns whose sign is flipped when direction is swapped.
    connector : str, default="-"
        String separator between bus0 and bus1 in the resulting "border" column.

    Returns
    -------
    pd.DataFrame
        Data with normalized link direction and a "border" column.
    """
    swap = df["bus0"] > df["bus1"]
    return df.assign(
        **{col: df[col].where(~swap, -df[col]) for col in cols},
        bus0=df["bus0"].where(~swap, df["bus1"]),
        bus1=df["bus1"].where(~swap, df["bus0"]),
    ).assign(border=lambda x: x.bus0 + connector + x.bus1)


def format_band_number(s: pd.Series) -> pd.Series:
    """
    Format a numeric price band attribute as a compact rounded string,
    e.g. 4.0 -> "4" and 564.0000000000001 -> "564".
    """
    return (
        pd.to_numeric(s, errors="coerce")
        .round(2)
        .map(lambda v: f"{v:.10g}")
        .astype(str)
    )


def parse_wscenario(s: pd.Series) -> pd.Series:
    """
    Convert weather scenario labels (eg. WS065) into their integer index.
    """
    return pd.to_numeric(s.astype(str).str.removeprefix("WS"), errors="coerce")


def split_unit_from_category(category_labels: pd.Series) -> tuple[pd.Series, pd.Series]:
    """
    Split units from category (carrier) labels in the dashboard
    """
    parts = category_labels.astype(str).str.extract(
        r"^(?P<carrier>.*?)\s*(?:\[(?P<unit>[^\]]*)\])?\s*$"
    )
    unit = parts.unit.str.replace("€", "EUR", regex=False).str.replace(
        r"_(e|H2)$", "", regex=True
    )
    return parts.carrier, unit


def parse_dashboard_header(df: pd.DataFrame) -> pd.DataFrame:
    """
    Parse the header of a sheet from a TYNDP TimeSeries Dashboard output file.

    All sheets, except "Installed Capacity", share the same structure:
    - Rows 1-4: Yearly values (min, max, average, and sum) of the hourly timeseries
    - Row 6: Market Zone
    - Row 7: Category (similar to carrier)
    - Row 8: Element (similar to type)
    - Row 9: Generation/Load, indicates flow direction.
    - Row 10: Hour labels, followed by the hourly values.

    Parameters
    ----------
    df : pd.DataFrame
        Raw sheet read without header.

    Returns
    -------
    pd.DataFrame
        One row per timeseries, indexed by its column in ``df``, with columns
        [min, max, avg, sum, bus, element, flow, carrier, unit].
    """
    col_keys = 1

    header = df.iloc[:NROWS_HEADER].copy()
    header.iloc[: len(STATS), col_keys] = STATS
    header = header.set_index(col_keys).T.dropna(how="all").dropna(how="all", axis=1)

    carrier, unit = split_unit_from_category(header["Category"])
    return (
        header.drop(columns="Category")
        .rename_axis(columns=None)  # drop the name 1 from set_index, it breaks query
        .rename(
            columns={
                "Market Zone": "bus",
                "Element": "element",
                "Generation/Load": "flow",
            }
        )
        .assign(carrier=carrier, unit=unit)
    )


def parse_installed_capacity(df: pd.DataFrame) -> pd.DataFrame:
    """
    Parse the sheet "Installed Capacity" from a TYNDP TimeSeries Dashboard output file.

    Parameters
    ----------
    df : pd.DataFrame
        Raw sheet read without header.

    Returns
    -------
    pd.DataFrame
        Long format with columns [carrier, unit, sheet, bus, value]
    """
    row_data, col_value = 2, 1

    carrier, unit = split_unit_from_category(df.iloc[row_data:, 0])
    columns = pd.MultiIndex.from_arrays(
        df.iloc[:row_data, col_value:].values, names=["sheet", "bus"]
    )

    return (
        df.iloc[row_data:, col_value:]
        .apply(pd.to_numeric, errors="coerce")
        .set_axis(columns, axis=1)
        .set_axis(pd.MultiIndex.from_arrays([carrier, unit], names=["carrier", "unit"]))
        .stack(["sheet", "bus"], future_stack=True)
        .rename("value")
        .reset_index()
        .dropna(subset=["value"])
    )


def get_dashboard_files(
    dashboard_dir: str | Path, planning_horizon: int, wscenario: int
) -> list[Path]:
    """
    List the TYNDP TimeSeries Dashboard files of a planning horizon and weather scenario.

    Parameters
    ----------
    dashboard_dir : str or Path
        Directory of the TimeSeries Dashboard files.
    planning_horizon : int
        Planning horizon.
    wscenario : int
        Weather scenario.

    Returns
    -------
    list[Path]
        Sorted paths to the TimeSeries Dashboard files, one per country.
    """
    files = sorted(
        Path(
            dashboard_dir, str(planning_horizon), f"Weather scenario {wscenario:03d}"
        ).glob("*_TimeSeriesDashboard_*.xlsx")
    )
    if not files:
        raise FileNotFoundError(
            f"No TimeSeries Dashboard files for planning year {planning_horizon} "
            f"and weather scenario WS{wscenario:03d}."
        )

    return files


def run_priorities(
    runs: list[str], run_parents: dict[str, str], scenarios: dict
) -> dict[str, int]:
    """
    Return the scheduling priority of each run and its parent, the highest first.

    Parents keep their order in ``runs``. Within a parent, the n-th weather scenario
    of every planning horizon shares the n-th priority level, so each horizon gets one
    weather scenario before any horizon gets a second. A parent gets its first level.
    """
    parents = list(dict.fromkeys(run_parents.get(run, run) for run in runs))
    ranks = {parent: (parents.index(parent), 0) for parent in parents}
    siblings: dict[tuple[str, int], int] = {}
    for run in runs:
        if run in run_parents:
            key = (run_parents[run], scenarios[run]["planning_horizons"][0])
            siblings[key] = siblings.get(key, -1) + 1
            ranks[run] = (parents.index(key[0]), siblings[key])
    order = sorted(set(ranks.values()), reverse=True)
    return {run: order.index(rank) + 1 for run, rank in ranks.items()}
