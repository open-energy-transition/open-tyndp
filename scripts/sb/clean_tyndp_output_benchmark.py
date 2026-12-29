# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT
"""
This script cleans the TYNDP market model output data for benchmarking.

Reads TYNDP market model (MM) MMStandardOutputFile xlsx files from:
- "Yearly Outputs" sheet for power and electricity data
- "Yearly H2 Outputs" sheet for hydrogen-specific data
- "Hourly Market Data" and "Hourly H2 Data" sheets for the hourly demand and marginal costs,
  also used to compute the hourly EU27 load-weighted electricity and hydrogen prices

Note: Currently, only NT scenario processing is supported.
"""

import logging
import re
from pathlib import Path

import country_converter as coco
import numpy as np
import pandas as pd

from scripts._helpers import (
    configure_logging,
    get_snapshots,
    set_scenario_config,
)
from scripts.sb._helpers import (
    align_demand_to_snapshots,
    convert_units,
    load_weighted_price,
    normalize_direction,
)

logger = logging.getLogger(__name__)


# Efficiencies for H2 power technologies
H2_POWER_EFF = {
    "Hydrogen CCGT": 0.59,
    "Hydrogen Fuel Cell": 0.5,
}  # TODO Remove hard coded values


# look up dictionary {name of plot: [sheet_name, output_type]}
LOOKUP_TABLES: dict[str, list[str]] = {
    "power_capacity": ["Yearly Outputs", "Installed Capacities [MW]"],
    "power_generation": [
        "Yearly Outputs",
        ["Annual generation [GWh]", "Dump energy [GWh]", "Unserved energy [GWh]"],
    ],
    "electricity_demand": [
        "Yearly Outputs",
        "Native Demand (excl. Pump load & Battery charge) [GWh]",
    ],
    "hydrogen_demand": [
        "Yearly H2 Outputs",
        "Native Demand (excl. H2 storage charge) [GWhH2]",
    ],
    "hydrogen_supply": ["Yearly H2 Outputs", "Annual generation [GWhH2]"],
    "electricity_demand_shedding_hours": [
        "Yearly Outputs",
        "Loss of load expectation [hour]  ",
    ],  # includes white space
    "hydrogen_demand_shedding_hours": [
        "Yearly H2 Outputs",
        "Loss of H2 load expectation [hour]  ",
    ],  # includes white space
    # prices
    "electricity_price": ["Yearly Outputs", "Marginal Cost Yearly Average [€]"],
    "electricity_price_excl_shed": [
        "Yearly Outputs",
        "Marginal Cost Yearly Average (excl. 3 000 €/MWh) [€]",
    ],
    "hydrogen_price": ["Yearly H2 Outputs", "Marginal Cost Yearly Average [€/MWhH2]"],
    "hydrogen_price_excl_shed": [
        "Yearly H2 Outputs",
        "Marginal Cost Yearly Average (excl. 3 000 €/MWhH2) [€/MWhH2]",
    ],
}

# look up dictionary for crossborder exchanges
CROSS_BORDER_DICT: dict[str, str] = {
    "electricity": "Crossborder exchanges",
    "H2": "Crossborder H2 exchanges",
}

# look up dictionary {category: column code} for the hourly sheets
HOURLY_CATEGORIES: dict[str, str] = {"Demand": "LOAD", "Marginal Cost": "Mgl Cost"}


def _load_mm_carrier_mapping(
    carrier_mapping_fn: str, tables: dict
) -> tuple[dict[str, dict], dict[str, dict]]:
    """
    Load mapping from TYNDP Market Model (MM) carrier names to benchmark carrier names.
    """
    tech_map = pd.read_csv(carrier_mapping_fn)
    output_map = {}
    for table, table_opts in tables.items():
        if table not in LOOKUP_TABLES:
            continue
        col = table_opts.get("mapping_col")
        if col is None:
            continue
        if col not in tech_map.columns:
            logger.warning(
                f"No existing mapping for table {table} in 'tyndp_technology_map.csv'."
            )
            continue
        output_map[table] = (
            tech_map[["tyndp_output_carrier", col]]
            .dropna(subset=["tyndp_output_carrier", col])
            .set_index("tyndp_output_carrier")[col]
            .to_dict()
        )

    # Extract H2 power techs separately
    h2_power_rename = {}
    for table, table_map in output_map.items():
        h2_techs = {k: table_map.pop(k) for k in H2_POWER_EFF if k in table_map}
        if h2_techs:
            h2_power_rename[table] = h2_techs

    return output_map, h2_power_rename


def load_crossborder_sheet(
    sheet_name: str,
    filepath: str | Path,
    skiprows: int = 5,
) -> pd.DataFrame:
    """
    Load the cross-border flow sheet from a TYNDP Market Model output file.

    Parameters
    ----------
    sheet_name : str
        Name of the Excel sheet to read.
    filepath : str or Path
        Path to the Excel file.
    skiprows : int, optional
        Number of header rows to skip. Default is 5.

    Returns
    -------
    pd.DataFrame
        DataFrame with normalized cross-border flow data.
    """
    df = pd.read_excel(
        filepath,
        sheet_name=sheet_name,
        skiprows=skiprows,
        usecols=lambda x: x not in [0],  # Skip column indice 0
        index_col=[0],
        nrows=6,
        header=None,
    )

    # set links names as column
    df = df.set_axis(df.iloc[5], axis=1).drop(df.index[-2:])

    # Rename column names
    df.rename(columns=lambda x: x.replace("UK", "GB"), inplace=True)
    df.rename(columns=lambda x: x.replace("_", " "), inplace=True)  # for H2

    # set index
    df.index.rename("Parameter", inplace=True)
    # rename axis for H2 flows to align with electricity
    df = df.rename(index=lambda x: x.replace("H2", ""))

    # normalize direction
    attributes = df.index
    df = normalize_direction(df.T, cols=attributes, buses_from_index=True)
    mask = df["Min [MW]:"] > df["Max [MW]:"]
    df = (
        df.assign(
            **{
                "tmp": lambda df: df["Max [MW]:"],
                "Max [MW]:": lambda df: np.where(
                    mask, df["Min [MW]:"], df["Max [MW]:"]
                ),
                "Min [MW]:": lambda df: np.where(mask, df["tmp"], df["Min [MW]:"]),
            }
        )
        .drop(columns="tmp")
        .T
    )

    # convert units
    df.loc["Sum [MWh]:"] = df.loc["Sum [GWh]:"].astype(float) * 1e3
    df.drop("Sum [GWh]:", inplace=True)
    df["unit"] = df.index.str.extract(r"\[(.*?)\]", expand=False)

    # rename index
    stats_labels = {
        "Avg [MW]:": "avg",
        "Max [MW]:": "max",
        "Min [MW]:": "min",
        "Sum [MWh]:": "sum",
    }
    df.rename(index=stats_labels, inplace=True)

    return df.sort_index()


def load_MM_sheet(
    table_name: str,
    filepath: str | Path,
    countries: list[str],
    eu27: list,
    mapping: dict[str, dict[str, str]],
    skiprows: int = 5,
) -> pd.DataFrame:
    """
    Read TYNDP market model sheet from xlsx file.

    Annual sheets have the same structure:
    - Rows 1-4: Metadata (Scenario, Simulator, Date, Status)
    - Row 5: Blank
    - Row 6: Headers (Output type, Output type, then country codes)
    - From row 7: Data rows with [output_type, technology, values...]

    Parameters
    ----------
    filepath : str or Path
        Path to the TYNDP market model xlsx file.
    table_name : str
        Name of the table from LOOKUP_TABLES (e.g., "power_capacity").
    countries : list[str]
        List of modelled countries.
    eu27 : list
        List of EU27 country codes.
    mapping : dict[str, dict[str, str]]
        Carrier mapping from market model carrier names to benchmarking carrier names per table.
    skiprows : int, default 5
        Number of metadata rows to skip.

    Returns
    -------
    pd.DataFrame
        Market Model data in long format (incl. EU27).
    """
    sheet_name, output_type = LOOKUP_TABLES[table_name]
    output_type = [output_type] if isinstance(output_type, str) else output_type

    df = pd.read_excel(
        filepath,
        sheet_name=sheet_name,
        skiprows=skiprows,
        header=0,
    )

    # Set multi-index
    level0 = df.iloc[:, 0].ffill()
    level1 = df.iloc[:, 1].fillna(level0)

    # Set as multiindex and keep remaining columns
    df.drop(df.columns[:2], inplace=True, axis=1)
    df.index = pd.MultiIndex.from_arrays([level0, level1])
    df.index.names = ["output_type", "carrier"]

    # Rename and group
    df = df.rename(index=mapping[table_name], level=1).groupby(level=[0, 1]).sum()
    df = df.loc[output_type].droplevel("output_type")
    # Only include mapped carriers
    mapped_carrier_mask = (df.index.isin(mapping[table_name].values())) | (
        df.index.isin(H2_POWER_EFF.keys())
    )
    if unmapped := df.index[~mapped_carrier_mask].tolist():
        logger.warning(
            f"No carrier mappings for table '{table_name}' for: {unmapped}. They will be excluded from the benchmarking for this table."
        )
    df = df[mapped_carrier_mask]

    # Rename and filter column names (buses)
    df.rename(
        columns=lambda x: x.replace("UK", "GB").replace("_H2", " H2"),
        inplace=True,
    )
    op = "sum" if "price" not in table_name else "mean"
    df_nodal = (
        df.T.groupby(df.columns)
        .agg(op)
        .T.reset_index()
        .melt(id_vars=["carrier"], var_name="bus")
    )
    df_nodal = df_nodal[df_nodal.bus.str.extract(r"^(?:IB)?(.{2})")[0].isin(countries)]

    # Add EU27 / Pan-EU load-weighted average for prices
    if "price" in table_name:
        df_eu = df_nodal
        bus_name = "Pan-EU"
        weights = (
            load_MM_sheet(
                table_name=f"{table_name.split('_')[0]}_demand",
                filepath=tyndp_output_file,
                countries=countries,
                eu27=eu27,
                mapping=mapping,
                skiprows=5,
            )
            .query("bus!='EU27'")
            .set_index("bus")
            .value
        )
        normalizer = weights.sum()
    else:
        df_eu = df_nodal[df_nodal.bus.str.extract(r"^(?:IB)?(.{2})")[0].isin(eu27)]
        bus_name = "EU27"
        weights = pd.Series(1.0, index=df_eu.bus.unique())
        normalizer = 1

    df_eu = (
        df_eu.assign(value=lambda x: x.bus.map(weights) * x.value)
        .groupby(by=["carrier"])
        .value.sum()
        .div(normalizer)
        .reset_index()
        .assign(bus=bus_name)
    )
    df = pd.concat([df_nodal, df_eu])

    # Add metadata
    df["unit"] = re.sub(
        r"€(/MWh)?",
        "EUR/MWh",
        re.search(r"\[(.*)]", output_type[0]).group(1).rstrip("H2"),
    )

    df["table"] = table_name
    if "price" not in table_name and "hours" not in table_name:
        df = convert_units(df)

    return df


def load_hourly_ts(
    sheet_name: str,
    filepath: str | Path,
    snapshots: pd.DatetimeIndex,
    carrier: str,
) -> pd.DataFrame:
    """
    Load hourly demand and marginal cost time series from a TYNDP Market Model Outputs Excel file.

    Parameters
    ----------
    sheet_name : str
        Name of the Excel sheet containing hourly data.
    filepath : str or Path
        Path to the TYNDP Market Model Outputs Excel file.
    snapshots : pd.DatetimeIndex
        Model snapshot index.
    carrier : str
        Energy carrier to load.

    Returns
    -------
    pd.DataFrame
        DataFrame of hourly values indexed by snapshot, with columns [category, bus]
        and the categories of ``HOURLY_CATEGORIES``.
    """
    prefix = f"{carrier}_" if carrier == "H2" else ""
    suffix = f" {carrier}" if carrier == "H2" else ""
    df = pd.read_excel(
        filepath,
        sheet_name=sheet_name,
        skiprows=12,
        index_col=1,
        engine="calamine",
    )
    hourly = {
        category: df.filter(like=f"{prefix}{code}").rename(
            lambda s: s.split("_")[0].replace("UK", "GB") + suffix, axis=1
        )
        for category, code in HOURLY_CATEGORIES.items()
    }
    hourly = pd.concat(hourly, axis=1, names=["category", "bus"])

    return align_demand_to_snapshots(hourly, snapshots, format="%d%b%H:%M")


def compute_mm_eu27_prices(
    hourly: pd.DataFrame, eu27: list[str], load_shedding: dict[str, float]
) -> pd.DataFrame:
    """
    Compute the hourly EU27 load-weighted prices from the TYNDP Market Model Outputs,
    including and excluding load shedding.

    The marginal costs of the EU27 market zones are weighted by their positive
    demand. Snapshots without Market Model Outputs are dropped.

    Parameters
    ----------
    hourly : pd.DataFrame
        Hourly marginal costs and demand with columns [carrier, category, bus].
    eu27 : list[str]
        List of EU27 country codes.
    load_shedding : dict[str, float]
        Load shedding cost per carrier.

    Returns
    -------
    pd.DataFrame
        Hourly EU27 load-weighted prices per carrier and a unit snapshot weighting.
    """
    countries = hourly.columns.get_level_values("bus").str.extract(r"^(?:IB)?(.{2})")[0]
    hourly = hourly.loc[:, countries.isin(eu27).values]
    price = hourly.xs("Marginal Cost", axis=1, level="category")
    load = hourly.xs("Demand", axis=1, level="category").clip(lower=0)
    carriers = price.columns.get_level_values("carrier")

    prices = load_weighted_price(price, load, carriers, load_shedding)

    missing = prices[carriers.unique()].isna().any(axis=1)
    if missing.any():
        logger.warning(
            f"Dropping {missing.sum()} of {len(prices)} snapshots without Market Model Outputs from the hourly EU27 prices."
        )

    return prices[~missing].assign(weight=1.0)


def set_load_sign(
    MM_data: pd.DataFrame,
    key_word: str = "load",
    tables: list = ["power_generation", "hydrogen_supply"],
) -> pd.DataFrame:
    """
    Set negative sign for load values in market model data.

    Identifies carriers containing the specified keyword in their name
    and negates their values to represent consumption/load.

    Parameters
    ----------
    MM_data : pd.DataFrame
        Market model data with columns 'carrier', 'table', and 'value'.
    key_word : str, default "load"
        Keyword to identify load carriers in the carrier column.
    tables : list, default ["power_generation", "hydrogen_supply"]
        List of table names to apply the sign conversion to.

    Returns
    -------
    pd.DataFrame
        DataFrame with negated values for identified load carriers.
    """
    load_i = MM_data[
        (MM_data.carrier.str.contains(key_word)) & MM_data.table.isin(tables)
    ].index
    MM_data.loc[load_i, "value"] *= -1
    return MM_data


def clean_MM_data_for_benchmarking(
    MM_data: pd.DataFrame,
    h2_power_rename: dict[str, dict[str, str]],
    offshore_hubs: bool = False,
) -> pd.DataFrame:
    """
    Clean market model data for benchmarking analysis.

    Performs the following operations:
    - Removes load and storage discharge entries
    - Reflects H2 CCGT and Fuel Cells consumptions in the yearly H2 demand
      and renames and aggregates them according to the given mapping
    - Sets Norway (NO) reported H2 price to 0 EUR/MWh_H2 as it has no H2 demand
    - Excludes price data for conventional offshore nodes when offshore hubs are modeled

    Parameters
    ----------
    MM_data : pd.DataFrame
        Market model data with columns 'carrier', 'table', and 'value'.
        Expected to contain power capacity and generation data.
    h2_power_rename : dict[str,dict[str,str]]
        Mapping of H2 power carrier names to their benchmarking name per table.
    offshore_hubs : bool, default False
        Whether offshore hubs are modeled.

    Returns
    -------
    pd.DataFrame
        Cleaned DataFrame with aggregated hydro capacities and
        standardized carrier names.
    """
    # remove load and storages
    MM_data = MM_data[~MM_data.carrier.str.contains(r"\(load\)|discharge")]

    # reflect H2 CCGT and fuel cells consumptions in the yearly H2 demand and supply
    h2_power = MM_data.query(
        "table=='power_generation' and carrier.isin(@H2_POWER_EFF)"
    ).copy()
    mask_eu27 = ~(h2_power["bus"] == "EU27")
    h2_power.loc[mask_eu27, "bus"] = h2_power.loc[mask_eu27, "bus"].str[:2] + " H2"
    h2_power["value"] /= h2_power["carrier"].map(H2_POWER_EFF)
    h2_power["table"] = "hydrogen_demand"

    h2_supply = h2_power.copy().drop("carrier", axis=1)
    h2_supply = (
        h2_supply.groupby([c for c in h2_supply.columns if c != "value"])
        .sum()
        .reset_index()
    )
    h2_supply["carrier"] = "undefined for generation"
    h2_supply["table"] = "hydrogen_supply"

    # Merge datasets
    MM_data = pd.concat([MM_data, h2_power, h2_supply])

    # Rename hydrogen power carriers for each table separately
    for tbl, rename_map in h2_power_rename.items():
        mask = MM_data["table"] == tbl
        MM_data.loc[mask, "carrier"] = MM_data.loc[mask, "carrier"].replace(rename_map)

    # Aggregate renamed carriers
    MM_data = (
        MM_data.groupby([c for c in MM_data.columns if c != "value"])
        .sum()
        .reset_index()
    )

    # Norway (NO) has no H2 demand, so its reported H2 price is set to 0 EUR/MWh_H2
    # to avoid misleading benchmark errors
    MM_data.loc[
        MM_data.table.str.contains("hydrogen_price") & MM_data.bus.str.contains("NO"),
        "value",
    ] = 0

    # When offshore hubs are modeled, exclude price data for conventional offshore nodes
    if offshore_hubs:
        offshore_node_conv = [  # noqa: F841
            "BEOF",
            "DEKF",
            "DKBH",
            "DKKF",
            "DKNS",
            "EEOF",
            "LTOF",
            "NL60",
            "NL6H",
            "NLA0",
            "NLBH",
            "NLLL",
        ]
        MM_data = MM_data.query(
            "~(bus.isin(@offshore_node_conv) and table.str.contains('price'))"
        )

    return MM_data


def clean_h2_imports_for_benchmarking(
    crossborder_h2: pd.DataFrame,
    eu27: list[str],
) -> pd.DataFrame:
    """
    Extracts H2 imports from external nodes/buses for hydrogen supply benchmarking.

    Filters crossborder H2 exchanges where bus0 starts with "X"
    and maps them to benchmark carriers:
    - XAmmonia: "ammonia imports"
    - Other X-nodes (eg. XDZ): "imports (renewable & low carbon)"

    Parameters
    ----------
    crossborder_h2 : pd.DataFrame
        H2 crossborder data from load_crossborder_sheet(), with row index
        [avg, bus0, bus1, max, min, sum] and border names as columns.
    eu27 : list[str]
        List of EU27 country codes (2-letter ISO).

    Returns
    -------
    pd.DataFrame
        DataFrame with columns [carrier, bus, unit, table, value] for each importing country and an EU27 aggregated row.
    """
    df = (
        crossborder_h2.loc[["bus0", "bus1", "sum"]]
        .rename(index={"bus0": "carrier", "bus1": "bus", "sum": "value"})
        .T.query("carrier.str.startswith('X', na=False)")
        .assign(
            carrier=lambda x: np.where(
                x.carrier == "XAmmonia",
                "ammonia imports",
                "imports (renewable & low carbon)",
            ),
            unit=crossborder_h2.loc["sum", "unit"],
            bus=lambda df: df.bus + " H2",
            table="hydrogen_supply",
        )
        .reset_index(drop=True)
    )

    df_eu27 = (
        df[df["bus"].str.extract(r"^(?:IB)?(.{2})")[0].isin(eu27)]
        .groupby("carrier")["value"]
        .sum()
        .reset_index()
        .assign(bus="EU27", unit="MWh", table="hydrogen_supply")
    )
    return pd.concat([df, df_eu27], ignore_index=True)


def clean_crossborder_for_benchmarking(df: pd.DataFrame) -> pd.DataFrame:
    """
    Clean crossborder data for benchmarking purposes.
    """
    unit_map = df.loc["sum"].xs("unit", level="border")
    df = (
        df.loc["sum"]
        .T.reset_index()
        .query("border!='unit'")
        .rename(columns={"sum": "value"})
        .assign(
            unit=lambda x: x.carrier.map(unit_map),
            table=lambda x: np.where(
                x.carrier == "electricity",
                "crossborder_electricity",
                "crossborder_hydrogen",
            ),
            carrier=lambda x: np.where(x.carrier == "electricity", "AC", x.carrier),
        )
        .reset_index(drop=True)
    )

    df = (
        normalize_direction(df.set_index("border"), ["value"], buses_from_index=True)
        .reset_index()
        .drop(columns=["bus0", "bus1"])
    )
    return df


def assign_meta_data(df, planning_horizon, scenario):
    df["scenario"] = f"TYNDP {scenario}"
    df["year"] = planning_horizon
    df["source"] = "TYNDP 2024 Market Model Outputs"


if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake(
            "clean_tyndp_output_benchmark",
            planning_horizons="2040",
            scenario="NT",
            configfiles="config/test/config.tyndp.yaml",
        )

    configure_logging(snakemake)
    set_scenario_config(snakemake)

    # Parameters
    options = snakemake.params["benchmarking"]
    scenario = snakemake.params["scenario"]
    planning_horizon = int(snakemake.wildcards.planning_horizons)
    countries = snakemake.params["countries"]

    # load carrier mapping
    mm_carrier_mapping, h2_power_rename = _load_mm_carrier_mapping(
        snakemake.input.carrier_mapping, options["tables"]
    )

    # currently only implemented for NT
    if scenario != "NT":
        logger.warning(
            "Processing of TYNDP output files currently only implemented for NT scenario. Exporting empty Data Frame"
        )
        pd.DataFrame().to_csv(snakemake.output.benchmarks)

    # EU27 country codes
    cc = coco.CountryConverter()
    eu27 = cc.EU27as("ISO2").ISO2.tolist()

    # TYNDP market model output file
    tyndp_output_file = snakemake.input.tyndp_output_file

    # Plots for which TYNDP market model output files provide data
    tables_to_process = [
        t for t in LOOKUP_TABLES.keys() if t in options["tables"].keys()
    ]

    logger.info(f"Processing tables: {', '.join(tables_to_process)}")

    benchmarks = {}
    for table in tables_to_process:
        benchmarks[table] = load_MM_sheet(
            table_name=table,
            filepath=tyndp_output_file,
            countries=countries,
            eu27=eu27,
            mapping=mm_carrier_mapping,
            skiprows=5,
        )

    MM_data = pd.concat(benchmarks).reset_index(drop=True)

    # set negative sign for loads
    MM_data = set_load_sign(MM_data)

    # clean data for benchmarking
    MM_data = clean_MM_data_for_benchmarking(
        MM_data,
        h2_power_rename=h2_power_rename,
        offshore_hubs=snakemake.params.offshore_hubs,
    )

    # load crossborder data
    logger.info(
        f"Processing tables of cross-border flows for: {', '.join(CROSS_BORDER_DICT.keys())}"
    )
    crossborder = {}
    for key in CROSS_BORDER_DICT.keys():
        crossborder[key] = load_crossborder_sheet(
            CROSS_BORDER_DICT[key], tyndp_output_file
        )
    crossborder_agg = pd.concat(crossborder, axis=1)
    crossborder_agg.columns.names = ["carrier", *crossborder_agg.columns.names[1:]]

    MM_data = pd.concat([MM_data, clean_crossborder_for_benchmarking(crossborder_agg)])

    # concatenate crossborder H2 imports to MM data for benchmarking
    MM_data = pd.concat(
        [MM_data, clean_h2_imports_for_benchmarking(crossborder["H2"], eu27)],
        ignore_index=True,
    )

    # load hourly demand and marginal cost time series
    logger.info("Processing hourly demand and marginal cost tables")
    snapshots = get_snapshots(
        snakemake.params.snapshots, snakemake.params.drop_leap_day
    )
    h2_ts = load_hourly_ts(
        sheet_name="Hourly H2 Data",
        filepath=tyndp_output_file,
        snapshots=snapshots,
        carrier="H2",
    )
    elec_ts = load_hourly_ts(
        sheet_name="Hourly Market Data",
        filepath=tyndp_output_file,
        snapshots=snapshots,
        carrier="electricity",
    )
    h2_demand_ts = h2_ts["Demand"].copy()
    prices_ts = pd.concat({"AC": elec_ts, "H2": h2_ts}, axis=1, names=["carrier"])
    if options["remove_last_day"]:
        prices_ts = prices_ts.iloc[:-24]

    # assign meta data
    assign_meta_data(MM_data, planning_horizon, scenario)
    assign_meta_data(crossborder_agg, planning_horizon, scenario)
    assign_meta_data(h2_demand_ts, planning_horizon, scenario)

    # Save data
    MM_data.to_csv(snakemake.output.benchmarks, index=False)
    crossborder_agg.to_csv(snakemake.output.crossborder)
    h2_demand_ts.to_csv(snakemake.output.h2_demand)
    elec_ts["Demand"].to_csv(snakemake.output.elec_demand)
    compute_mm_eu27_prices(prices_ts, eu27, snakemake.params.load_shedding).to_csv(
        snakemake.output.prices, float_format="%.2f"
    )
