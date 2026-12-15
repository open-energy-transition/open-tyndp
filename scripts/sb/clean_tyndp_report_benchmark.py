# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT
"""
This script cleans the raw TYNDP 2026 Scenarios Report Data that will be used for benchmarking.

It reads and processes all the tables defined in the configuration file. The correct indexes
and headers are then assigned. The data structure is subsequently converted to a long format.
Finally, the units are converted to standard units: MW for power units and MWh for energy units.
The synthetic fuel supply is converted from fuel energy to H2 equivalent with the configured
efficiencies.
"""

import logging
import multiprocessing as mp
from functools import partial

import pandas as pd
from tqdm import tqdm

from scripts._helpers import (
    configure_logging,
    set_scenario_config,
)
from scripts.sb._helpers import SCENARIO_DICT, convert_units

logger = logging.getLogger(__name__)


def _process_index(
    df: pd.DataFrame, index_col: list[int], names: list[str], nrows: int = None
) -> pd.DataFrame:
    """
    Process index columns to create proper index structure.

    Parameters
    ----------
    df : pd.DataFrame
        DataFrame with indices in data columns.
    index_col : list[int]
        List of Excel column indices for index.
    names : list[str]
        List of index names.
    nrows : int, optional
        Number of rows to process. If None (default), process all rows.

    Returns
    -------
    pd.DataFrame
        DataFrame with proper index.
    """
    if nrows:
        df = df[:nrows]

    index_array = [i - 1 for i in index_col]
    df = df.iloc[:, min(index_array) :]
    if len(index_col) > 1:
        df.loc[:, index_array] = df.loc[:, index_array].ffill()

    df = df.set_index(index_array)
    df.index.names = names

    return df


def _process_header(
    df: pd.DataFrame, header: list[int], names: list[str], ncolumns: int = None
) -> pd.DataFrame:
    """
    Process header rows to create proper column structure.

    Parameters
    ----------
    df : pd.DataFrame
        DataFrame with headers in data rows.
    header : list[int]
        List of Excel row indices for headers.
    names : list[str]
        List of column names.
    ncolumns : int, optional
        Number of columns to process. If None (default), use all columns.

    Returns
    -------
    pd.DataFrame
        DataFrame with proper column headers.
    """
    if ncolumns:
        df = df.iloc[:, : (ncolumns - df.index.nlevels) - 1]

    header_array = []
    for hdr_i in header:
        hdr = df.iloc[hdr_i - 1]
        if len(header) > 1:
            hdr = hdr.infer_objects(copy=False).ffill()
        header_array.append(hdr.values)

    if not header_array:
        return df

    if len(header_array) == 1:
        df.columns = header_array[0]
    else:
        df.columns = pd.MultiIndex.from_arrays(header_array)

    df = df.iloc[max(header) :].dropna(how="all")
    df = df.loc[df.index.dropna(), df.columns.dropna()]
    df = df.infer_objects(copy=False).fillna(0.0)

    df.columns.names = names

    return df


def _add_identifier(s: str) -> str:
    """
    Add institution identifier to scenario name.
    """
    if s.startswith("TYNDP") or s.startswith("EC"):
        return s
    elif any(i in s for i in ["NT", "HEV", "LEV"]):
        return "TYNDP " + s
    elif any(i in s for i in ["IA", "S3"]):
        return "EC IA S3"
    else:
        return s


def add_report_carrier_mappings(carrier_mapping_fn: str, tables: dict) -> None:
    """
    Load report carrier mappings from the carrier mapping file and apply them
    to the `mapping` configuration dictionary of each table.

    Parameters
    ----------
    carrier_mapping_fn : str
        Path to csv file with carrier mapping.
    tables : dict
        Dictionary defining the benchmarking tables. When the `mapping_col` key is
        defined in the configuration, the loaded carrier mapping will be added to
        the dictionary with the `mapping` key.

    Returns
    -------
    None
        Modifies the tables dictionary in place by adding the mapping for each table.
    """
    tech_map = pd.read_csv(carrier_mapping_fn)
    for table, table_opts in tables.items():
        col = table_opts.get("mapping_col")
        if col is None:
            continue
        if (
            "tyndp_report_carrier" not in tech_map.columns
            or col not in tech_map.columns
        ):
            logger.warning(
                f"No existing mapping for table {table} in 'tyndp_technology_map.csv'."
            )
            continue
        table_opts["mapping"] = (
            tech_map[["tyndp_report_carrier", col]]
            .dropna(subset=["tyndp_report_carrier", col])
            .assign(
                tyndp_report_carrier=lambda x: (
                    x["tyndp_report_carrier"].str.lower().str.rstrip("* ")
                )
            )
            .set_index("tyndp_report_carrier")[col]
            .to_dict()
        )


def clean_data_for_benchmarking(
    table: str,
    df: pd.DataFrame,
    mapping: dict = {},
    synfuel_efficiency: dict[str, dict[int, float]] | None = None,
) -> pd.DataFrame:
    """
    Clean report data by removing non-modelled carriers, renaming and grouping
    the remaining ones together according to the specified mapping.

    The synthetic fuel supply is reported in fuel energy and converted to H2
    equivalent to match the model and the dashboard.

    Parameters
    ----------
    table : str
        Benchmarking table name.
    df : pd.DataFrame
        DataFrame containing report values for benchmarking.
    mapping : dict, optional
        Carrier mapping from report carrier names to benchmarking carrier names.
        Default is {} (no renaming applied).
    synfuel_efficiency : dict[str, dict[int, float]], optional
        Efficiencies from H2 equivalent to fuel energy per synthetic fuel and year.
        Required for the synthetic fuel supply table.

    Returns
    -------
    pd.DataFrame
        Dataframe with report data cleaned for benchmarking.
    """
    # Keep aggregated electricity demand - Input data for Open-TYNDP is provided in aggregated form
    if table == "electricity_demand":
        df = df[df.carrier.isin(["native demand", "for hhps"])]

    # Drop total for Methane demand
    elif table == "methane_demand":
        df = df[df.carrier != "total"]

    # Drop total for Hydrogen demand
    elif table == "hydrogen_demand":
        df = df[df.carrier != "total"]

    # Drop non-modeled FED carriers and total
    elif table == "final_energy_demand":
        df = df[~df.carrier.isin(["total", "heat", "solids", "others", "ammonia"])]

    # Drop total for Power generation
    elif table == "power_generation":
        df = df[df.carrier != "total generation"]

    elif table == "energy_imports":
        df = df[~df.carrier.isin(["sum", "total", "ammonia", "solids"])]
    elif table == "ev_charging":
        df = df[df.carrier.str.startswith("v2g")]

    # Remove aggregated values
    else:
        df = df[~df.carrier.isin(["sum", "aggregated", "total generation", "total"])]

    # Rename carriers via mapping and aggregate carriers with the same mapped name
    unmapped = set(df.carrier).difference(set(mapping))
    if unmapped:
        logger.warning(
            f"Table '{table}': carriers {unmapped} are not listed in mapping. Carrier names are kept unchanged."
        )
    df.loc[:, "carrier"] = df.loc[:, "carrier"].map(lambda x: mapping.get(x, x))
    df = df.groupby([c for c in df.columns if c != "value"]).sum().reset_index()

    if table == "synfuel_supply":
        fuel = df.carrier.str.split(" (", regex=False).str[0]
        df["value"] /= [synfuel_efficiency[f][y] for f, y in zip(fuel, df.year)]

    return df


def load_benchmark(
    benchmarks_raw: dict[str, pd.DataFrame], table: str, options: dict
) -> pd.DataFrame:
    """
    Load and process benchmark data from TYNDP Excel sheets.

    Cells containing only whitespace are treated as empty. Sheets without a
    scenario dimension are assigned the scenario configured under `report: scenario`.
    An index level named `origin` is appended to the carrier name, e.g.
    "Methane (Imports)", to distinguish carriers listed under several origins.

    Parameters
    ----------
    benchmarks_raw : dict[str, pd.DataFrame]
        Dictionary of pandas DataFrames from Excel sheets, keyed by sheet name.
    table : str
        Name of table to load.
    options : dict
        Full benchmarking configuration.

    Returns
    -------
    pd.DataFrame
        Cleaned benchmark data in long format.
    """

    opt = options["tables"][table]
    if "report" not in opt["rfc_sources"]:
        return pd.DataFrame()
    table_type = opt["table_type"]
    if table_type != "scenario_comparison":
        logger.warning(f"Table type '{table_type}' not implemented yet")
        return pd.DataFrame()

    # Parameters
    df = benchmarks_raw[opt["report"]["sheet_name"]]
    df = df.mask(df.map(lambda x: isinstance(x, str) and not x.strip()))
    nrows = opt["report"].get("nrows", None)
    ncolumns = opt["report"].get("ncolumns", None)
    names = opt["report"]["names"]

    index_col = opt["report"]["index_col"]
    if isinstance(index_col, int):
        index_col = [index_col]

    header = opt["report"]["header"]
    if isinstance(header, int):
        header = [header]

    # Process row indexes and headers
    df = _process_index(df, index_col, names["index"], nrows)
    df = _process_header(df, header, names["column"], ncolumns)

    # Convert to long format
    if df.columns.nlevels > df.index.nlevels:
        id_vars = [
            tuple(df.index.names + [""] * (df.columns.nlevels - df.index.nlevels))
        ]
    else:
        id_vars = df.index.names
    df_long = df.reset_index().melt(id_vars=id_vars)
    df_long.columns = [i[0] if isinstance(i, tuple) else i for i in df_long.columns]

    # Apply unit conversion
    df_long["unit"] = opt["unit"]
    df_converted = convert_units(df_long)

    # Add table identifier
    df_converted["table"] = table

    # Clean data
    if "scenario" not in df_converted.columns:
        df_converted["scenario"] = opt["report"]["scenario"]
    df_converted["scenario"] = (
        df_converted["scenario"]
        .replace(SCENARIO_DICT, regex=True)
        .apply(_add_identifier)
    )

    if "origin" in df_converted.columns:
        df_converted["carrier"] = (
            df_converted["carrier"] + " (" + df_converted.pop("origin") + ")"
        )

    df_converted["year"] = df_converted["year"].astype(int)
    df_converted["carrier"] = df_converted["carrier"].str.lower().str.rstrip("* ")

    df_clean = clean_data_for_benchmarking(
        table,
        df_converted,
        mapping=opt.get("mapping", {}),
        synfuel_efficiency=opt.get("synfuel_efficiency"),
    )

    return df_clean


if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake("clean_tyndp_report_benchmark")

    configure_logging(snakemake)
    set_scenario_config(snakemake)

    # Parameters
    options = snakemake.params["benchmarking"]

    # Map TYNDP report carrier names to benchmarking carrier names
    add_report_carrier_mappings(snakemake.input.carrier_mapping, options["tables"])

    # Read benchmarks
    logger.info("Reading raw benchmark data")
    sheet_names = [
        j["report"]["sheet_name"]
        for j in options["tables"].values()
        if j.get("report", {}).get("sheet_name")
    ]
    benchmarks_raw = pd.read_excel(
        snakemake.input.scenarios_figures,
        sheet_name=sheet_names,
        header=None,
        engine="calamine",
    )

    logger.info("Parsing benchmark data")
    tqdm_kwargs = {
        "ascii": False,
        "unit": " benchmark",
        "total": len(options["tables"]),
        "desc": "Loading TYNDP benchmark data",
    }

    func = partial(
        load_benchmark,
        benchmarks_raw,
        options=options,
    )

    with mp.Pool(processes=snakemake.threads) as pool:
        benchmarks = list(
            tqdm(pool.imap(func, options["tables"].keys()), **tqdm_kwargs)
        )

    # Combine all benchmark data
    benchmarks_combined = pd.concat(benchmarks, ignore_index=True).assign(
        source="TYNDP 2026 Scenarios Report", bus="EU27"
    )
    if benchmarks_combined.empty:
        logger.warning("No benchmark data was successfully processed")

    # Save data
    benchmarks_combined.to_csv(snakemake.output.benchmarks, index=False)
