# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT
"""
Builds thermal generation profiles from the TYNDP 2026 TimeSeries Dashboards.

The hourly E-Market generation of nuclear and fossil power plants is normalized by their
installed capacity in each market node:

- Nuclear availability profiles are resampled weekly, retaining the maximum availability
  factor per week. This accounts for maintenance schedules and forced outages, which are
  not given in the PEMMDB.
- Fossil dispatch shares are kept hourly per technology. They give the share of installed
  capacity dispatched in the dashboards, which caps the PEMMDB must-run. This accounts for
  must-run shed in low-price hours.

The profiles are derived from the weather scenario selected for the planning horizon in
``wscenarios_tyndp``.

Outputs
-------
- `resources/tyndp_thermal_profiles/nuclear_p_max_pu_{horizon}.csv`: weekly nuclear availability factor per bus.
- `resources/tyndp_thermal_profiles/dispatch_share_{horizon}.csv`: hourly fossil generation share of installed capacity per bus and technology.
"""

import logging
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

import pandas as pd

from scripts._helpers import (
    configure_logging,
    get_snapshots,
    set_scenario_config,
)
from scripts.sb._helpers import (
    CAPACITY_SHEET,
    NROWS_HEADER,
    check_snapshot_year,
    convert_units,
    format_bz_names,
    get_dashboard_files,
    get_wscenario,
    parse_dashboard_header,
    parse_installed_capacity,
)
from scripts.sb.build_tyndp_pemmdb_data import PEMMDB_SHEET_MAPPING

logger = logging.getLogger(__name__)

FOSSIL_TECHS = [
    tech
    for tech, sheet in PEMMDB_SHEET_MAPPING.items()
    if sheet == "Thermal" and tech not in ["Nuclear", "Hydrogen"]
]
# SK also reports its lignite biofuel units under "Lignite {type} Bio", which this suffix
# excludes to avoid double counting
BIOFUEL_SUFFIX = " biofuel"


def get_fossil_technologies(fn: str) -> tuple[pd.DataFrame, pd.Series]:
    """
    Read the fossil thermal technologies from the TYNDP technology mapping.

    Parameters
    ----------
    fn : str
        Path to the TYNDP technology mapping.

    Returns
    -------
    tuple[pd.DataFrame, pd.Series]
        Technology mapping with the additional column ``pemmdb_name``
        ("{pemmdb_carrier} {pemmdb_type}"), and the technology index indexed by
        dashboard carrier.
    """
    techs = (
        pd.read_csv(fn)
        .query("pemmdb_carrier in @FOSSIL_TECHS")
        .dropna(subset="open_tyndp_index")
        .assign(pemmdb_name=lambda df: df.pemmdb_carrier + " " + df.pemmdb_type)
    )
    carrier_index = techs.dropna(subset="tyndp_dashboard_carrier").set_index(
        "tyndp_dashboard_carrier"
    )["open_tyndp_index"]
    return techs, carrier_index


def is_selected(carrier: pd.Series, carriers: list[str]) -> pd.Series:
    """
    Flag the given dashboard carriers and the biofuel carriers.

    Parameters
    ----------
    carrier : pd.Series
        Dashboard carriers.
    carriers : list[str]
        Dashboard carriers to select in addition to the biofuel carriers.

    Returns
    -------
    pd.Series
        True for selected carriers.
    """
    return carrier.isin(carriers) | carrier.str.endswith(BIOFUEL_SUFFIX)


def read_dashboard_output(
    fn: Path, carriers: list[str]
) -> tuple[pd.DataFrame, pd.Series] | None:
    """
    Read the hourly generation and installed capacity from a TYNDP TimeSeries Dashboard file.

    Parameters
    ----------
    fn : Path
        Path to the TimeSeries Dashboard file of one country.
    carriers : list[str]
        Dashboard carriers to read in addition to the biofuel carriers.

    Returns
    -------
    tuple[pd.DataFrame, pd.Series] | None
        Hourly E-Market generation with (bus, carrier, element) columns, and the E-Market
        installed capacity indexed by (bus, carrier). None if the country has no capacity
        for the carriers.
    """
    with pd.ExcelFile(fn, engine="calamine") as file:
        capacity = (
            parse_installed_capacity(
                pd.read_excel(file, sheet_name=CAPACITY_SHEET, header=None)
            )
            .query("sheet == 'E-Market' and value > 0")
            .loc[lambda df: is_selected(df.carrier, carriers)]
            .pipe(convert_units)
            .set_index(["bus", "carrier"])
            .value
        )
        if capacity.empty:
            return None
        df = pd.read_excel(file, sheet_name="E-Market", header=None)

    # Hourly values start after the header and the row of hour labels
    header = parse_dashboard_header(df).loc[
        lambda df: is_selected(df.carrier, carriers)
    ]
    generation = (
        df.loc[NROWS_HEADER + 1 :, header.index]
        .astype(float)
        .set_axis(
            pd.MultiIndex.from_frame(header[["bus", "carrier", "element"]]), axis=1
        )
    )

    return generation, capacity


def align_to_snapshots(df: pd.DataFrame, snapshots: pd.DatetimeIndex) -> pd.DataFrame:
    """
    Index the dashboard hours by the snapshots, format the bus names and sort the columns.

    Parameters
    ----------
    df : pd.DataFrame
        Hourly dashboard profiles with bus names, or bus and technology keys, as columns.
    snapshots : pd.DatetimeIndex
        Snapshots of the same length as the dashboard hours.

    Returns
    -------
    pd.DataFrame
        Profiles indexed by snapshot, with formatted bus names as sorted columns.
    """
    return (
        df.set_axis(snapshots)
        .rename(columns=format_bz_names)
        .rename_axis(index="snapshot", columns=None)
        .sort_index(axis=1)
    )


def map_fossil_columns(
    columns: pd.MultiIndex, carrier_index: pd.Series, techs: pd.DataFrame
) -> pd.DataFrame:
    """
    Map the fossil and biofuel dashboard columns to the Open-TYNDP technology index.

    Fossil columns are mapped by their dashboard carrier. Biofuel columns are mapped by
    their element name "{bus} {pemmdb_name} Bio", in which SK inserts "G2" after the
    PEMMDB carrier (e.g. "SK00 Lignite G2 new Bio").

    Parameters
    ----------
    columns : pd.MultiIndex
        Dashboard columns with levels (bus, carrier, element).
    carrier_index : pd.Series
        Technology index indexed by fossil dashboard carrier.
    techs : pd.DataFrame
        Fossil technologies from :func:`get_fossil_technologies`.

    Returns
    -------
    pd.DataFrame
        Formatted bus, technology index (NaN for other carriers) and biofuel flag per
        column.
    """
    cols = columns.to_frame(index=False)
    biofuel = cols.carrier.str.endswith(BIOFUEL_SUFFIX)
    pemmdb_name = cols.element.str.removesuffix(" Bio").str.replace(
        r"^\S+ | G2", "", regex=True
    )
    name_index = techs.set_index("pemmdb_name").open_tyndp_index
    index = pemmdb_name.map(name_index).where(biofuel, cols.carrier.map(carrier_index))

    unmapped = cols.element[biofuel & index.isna()]
    assert unmapped.empty, (
        f"Biofuel dashboard elements without matching technology: {unmapped.tolist()}"
    )

    return pd.DataFrame(
        {
            "bus": cols.bus.map(format_bz_names),
            "technology": index,
            "biofuel": biofuel,
        }
    )


def read_dashboards(
    files: list[Path], carriers: list[str], threads: int
) -> tuple[pd.DataFrame, pd.Series]:
    """
    Read the hourly generation and installed capacity from all TimeSeries Dashboard files.

    Parameters
    ----------
    files : list[Path]
        Paths to the TimeSeries Dashboard files, one per country.
    carriers : list[str]
        Dashboard carriers to read in addition to the biofuel carriers.
    threads : int
        Number of worker processes.

    Returns
    -------
    tuple[pd.DataFrame, pd.Series]
        Hourly E-Market generation with (bus, carrier, element) columns, and the E-Market
        installed capacity indexed by (bus, carrier).
    """
    read_output = partial(read_dashboard_output, carriers=carriers)
    with ProcessPoolExecutor(max_workers=threads) as executor:
        outputs = [
            output for output in executor.map(read_output, files) if output is not None
        ]
    generation = pd.concat([gen for gen, _ in outputs], axis=1)
    capacity = pd.concat([cap for _, cap in outputs])
    return generation, capacity


def build_nuclear_availability(
    generation: pd.DataFrame, capacity: pd.Series, sns: pd.DatetimeIndex
) -> pd.DataFrame:
    """
    Build the weekly nuclear availability factor per bus.

    Parameters
    ----------
    generation : pd.DataFrame
        Hourly dashboard generation with (bus, carrier, element) columns.
    capacity : pd.Series
        Dashboard installed capacity indexed by (bus, carrier).
    sns : pd.DatetimeIndex
        Hourly snapshots of the dashboard year.

    Returns
    -------
    pd.DataFrame
        Maximum availability factor per week, indexed by snapshot with buses as columns.
    """
    return (
        generation.xs("Nuclear", level="carrier", axis=1)
        .droplevel("element", axis=1)
        .div(capacity.xs("Nuclear", level="carrier"))
        .clip(upper=1.0)  # clean rounding noise
        .pipe(align_to_snapshots, sns)
        .resample("W")
        .transform("max")
    )


def build_dispatch_shares(
    generation: pd.DataFrame,
    capacity: pd.Series,
    pemmdb_capacity: pd.Series,
    techs: pd.DataFrame,
    carrier_index: pd.Series,
    id_col: str,
    sns: pd.DatetimeIndex,
) -> pd.DataFrame:
    """
    Build the hourly fossil dispatch share of installed capacity per bus and technology.

    Parameters
    ----------
    generation : pd.DataFrame
        Hourly dashboard generation with (bus, carrier, element) columns.
    capacity : pd.Series
        Dashboard installed capacity indexed by (bus, carrier).
    pemmdb_capacity : pd.Series
        PEMMDB installed capacity indexed by (bus, technology).
    techs : pd.DataFrame
        Fossil technologies from :func:`get_fossil_technologies`.
    carrier_index : pd.Series
        Technology index indexed by fossil dashboard carrier.
    id_col : str
        Technology mapping column that identifies the output technologies.
    sns : pd.DatetimeIndex
        Hourly snapshots of the dashboard year.

    Returns
    -------
    pd.DataFrame
        Dispatch shares indexed by snapshot, with "{bus} {technology}" columns.
    """
    columns = map_fossil_columns(generation.columns, carrier_index, techs)
    fossil = columns.technology.notna().to_numpy()
    fossil_generation = generation.loc[:, fossil].set_axis(
        pd.MultiIndex.from_frame(columns.loc[fossil, ["bus", "technology"]]), axis=1
    )
    dashboard_capacity = (
        capacity[capacity.index.isin(carrier_index.index, level="carrier")]
        .rename(format_bz_names, level="bus")
        .rename(carrier_index, level="carrier")
        .rename_axis(["bus", "technology"])
    )

    # The dashboards split each PEMMDB technology into fossil and biofuel units by unit
    # count, whereas Open-TYNDP models both in one link with the PEMMDB capacity
    # TODO: drop the biofuel elements once the biofuel share of thermal plants is modelled
    biofuel = pd.MultiIndex.from_frame(
        columns.loc[columns.biofuel, ["bus", "technology"]]
    ).unique()
    fossil_capacity = pd.concat(
        [
            dashboard_capacity.drop(biofuel, errors="ignore"),
            pemmdb_capacity.loc[biofuel],
        ]
    )

    # Grouped technologies share sum(generation) / sum(capacity)
    ids = techs.set_index("open_tyndp_index", drop=False)[id_col]
    generation_by_id = (
        fossil_generation.rename(columns=ids, level="technology")
        .T.groupby(level=["bus", "technology"])
        .sum()
        .T
    )
    capacity_by_id = (
        fossil_capacity.rename(ids, level="technology")
        .groupby(level=["bus", "technology"])
        .sum()
    )
    dispatch_share = generation_by_id.div(capacity_by_id).clip(upper=1.0)
    dispatch_share.columns = dispatch_share.columns.map(" ".join)
    return dispatch_share.pipe(align_to_snapshots, sns)


if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake(
            "build_tyndp_thermal_profiles",
            horizon="2030",
            configfiles="config/config.tyndp.yaml",
            run="NT",
        )
    configure_logging(snakemake)
    set_scenario_config(snakemake)

    # Parameters
    planning_horizon = int(snakemake.wildcards.horizon)
    wscenario = get_wscenario(snakemake.params.wscenarios, planning_horizon)
    id_col = (
        "open_tyndp_type"
        if snakemake.params.group_tyndp_conventionals
        else "open_tyndp_index"
    )
    logger.info(
        f"Building thermal profiles for {planning_horizon}, weather scenario WS{wscenario:03d}"
    )

    # Dashboards cover 8760 hours without a year, hence align them to the snapshot year
    year = get_snapshots(snakemake.params.snapshots)[0].year
    check_snapshot_year(
        year, snakemake.params.drop_leap_day, data_type="thermal profile"
    )
    sns = get_snapshots(
        {"start": f"{year}-01-01", "end": f"{year + 1}-01-01", "inclusive": "left"},
        drop_leap_day=True,
    )

    # Load inputs
    techs, carrier_index = get_fossil_technologies(snakemake.input.carrier_mapping)
    pemmdb_capacity = (
        pd.read_csv(snakemake.input.pemmdb_capacities)
        .query("p_nom > 0")
        .set_index(["bus", "index_carrier"])
        .p_nom.rename_axis(["bus", "technology"])
    )
    dashboard_files = get_dashboard_files(
        snakemake.input.dashboard_dir, planning_horizon, wscenario
    )
    generation, capacity = read_dashboards(
        dashboard_files, ["Nuclear", *carrier_index.index], snakemake.threads
    )

    # Build profiles
    nuclear = build_nuclear_availability(generation, capacity, sns)
    dispatch_share = build_dispatch_shares(
        generation, capacity, pemmdb_capacity, techs, carrier_index, id_col, sns
    )

    # Export
    nuclear.to_csv(snakemake.output.nuclear)
    dispatch_share.to_csv(snakemake.output.dispatch_share)
