# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT
"""
This script computes accuracy indicators for comparing workflow results against reference data
from the TYNDP 2026 Scenarios Report and the TYNDP 2026 dashboard outputs.

Benchmarks are computed per table only for planning years available in both the workflow results
and the reference data.

This module implements a methodology introduced by Wen et al. (2022) for evaluating performance of energy system
models using multiple accuracy indicators.
"""

import logging
import multiprocessing as mp
from functools import partial
from pathlib import Path

import numpy as np
import pandas as pd
from tqdm import tqdm

from scripts._helpers import configure_logging, set_scenario_config
from scripts.build_tyndp_network import extract_country
from scripts.sb._helpers import MODEL_SOURCE, get_version

logger = logging.getLogger(__name__)

# Small value added to denominators of the accuracy indicators to avoid division by zero
EPS = 1e-6

SOURCES_MAP = {
    "dashboard_out": "TYNDP 2026 Dashboard Outputs",
    "report": "TYNDP 2026 Scenarios Report",
}


def aggregate_to_reference_zones(
    df: pd.DataFrame, model_col: str = MODEL_SOURCE
) -> pd.DataFrame:
    """
    Aggregate model buses to their country where the reference reports the
    country as a single zone only, e.g. Italy in the TYNDP 2026 dashboard
    outputs for 2050.

    Prices are averaged over the zones, all other values are summed.

    Parameters
    ----------
    df : pd.DataFrame
        Combined DataFrame containing both Open-TYNDP and TYNDP reference data.
    model_col : str, default MODEL_SOURCE
        Source name of model values.

    Returns
    -------
    pd.DataFrame
        Combined data with the model buses of single zone countries aggregated.
    """
    df = df.reset_index(drop=True)
    keys = ["table", "year", "bus"]
    reference = pd.MultiIndex.from_frame(df.loc[df.source.ne(model_col), keys].dropna())
    model = df[df.source.eq(model_col) & df.bus.notna()]
    country = model.bus.map(extract_country)
    in_reference = pd.MultiIndex.from_frame(model[keys]).isin(reference)
    country_in_reference = pd.MultiIndex.from_frame(
        model[["table", "year"]].assign(bus=country)
    ).isin(reference)
    rows = model.index[country_in_reference & ~in_reference]
    if rows.empty:
        return df

    zones = df.loc[rows].assign(bus=country[rows])
    cols = zones.columns.drop("value").tolist()
    is_price = zones.table.str.contains("price")
    aggregated = pd.concat(
        [
            zones[~is_price]
            .groupby(cols, dropna=False, as_index=False)
            .value.sum(min_count=1),
            zones[is_price].groupby(cols, dropna=False, as_index=False).value.mean(),
        ]
    )
    logger.info(
        "Aggregating model buses to single zone countries of the reference: "
        f"{', '.join(sorted(zones.bus.unique()))}"
    )
    return pd.concat([df.drop(rows), aggregated], ignore_index=True)


def load_data(
    benchmarks_fn: str,
    results_fn: str,
    scenario: str,
    dashboard_data_fn: str = "",
    model_col: str = MODEL_SOURCE,
    price_weighting: str | None = None,
) -> pd.DataFrame:
    """
    Load Open-TYNDP results and TYNDP reference data.

    Only tables and years for which both Open-TYNDP results and at least one
    reference source are available are kept.

    Parameters
    ----------
    benchmarks_fn : str
        Path to the TYNDP 2026 Scenarios Report benchmark data file.
    results_fn : str
        Path to the Open-TYNDP results data file.
    scenario : str
        Name of scenario to compare.
    dashboard_data_fn : str, optional
        Path to the TYNDP 2026 dashboard data file.
    model_col : str, default MODEL_SOURCE
        Source name of model values.
    price_weighting : str, optional
        Variant of the prices weighted over weather scenarios to benchmark, e.g.
        "probability_weighted": the tables `{table}_{price_weighting}` are benchmarked as `{table}`.

    Returns
    -------
    pd.DataFrame
        Combined DataFrame containing both Open-TYNDP and TYNDP reference data.

    """

    # Load data
    logger.info("Loading benchmark using TYNDP reference data and Open-TYNDP")
    benchmarks_tyndp = pd.read_csv(benchmarks_fn).query("scenario==@scenario")
    benchmarks_n = []
    for fn in results_fn:
        benchmarks_n.append(pd.read_csv(fn).query("scenario==@scenario"))
    benchmarks_n = pd.concat(benchmarks_n)
    benchmarks_raw = [benchmarks_tyndp, benchmarks_n]

    # Add TYNDP 2026 dashboard outputs (optional)
    if dashboard_data_fn:
        dashboard_data = pd.concat([pd.read_csv(fn) for fn in dashboard_data_fn])
        if not dashboard_data.empty:
            benchmarks_raw.append(dashboard_data)
        else:
            logger.info(
                "Skipping comparison with TYNDP 2026 dashboard outputs, as only available for NT."
            )

    benchmarks_raw = pd.concat(benchmarks_raw).dropna(how="all", axis=1)
    if price_weighting:
        benchmarks_raw["table"] = benchmarks_raw.table.str.removesuffix(
            f"_{price_weighting}"
        )

    # Filter common years
    is_model = benchmarks_raw.source.eq(model_col)
    has_model = is_model.groupby([benchmarks_raw.table, benchmarks_raw.year]).transform(
        "any"
    )
    has_reference = (
        (~is_model)
        .groupby([benchmarks_raw.table, benchmarks_raw.year])
        .transform("any")
    )
    benchmarks_raw = benchmarks_raw[has_model & has_reference]
    benchmarks_raw = aggregate_to_reference_zones(benchmarks_raw, model_col)

    # Add Country column
    def _bus_to_country(bus: str) -> str:
        if bus in ["EU27", "Pan-EU"]:
            return bus
        if bus.startswith("Ammonia"):
            return "Ammonia"
        return extract_country(bus)

    benchmarks_raw.loc[:, "country"] = benchmarks_raw["bus"].map(
        lambda x: _bus_to_country(x) if pd.notna(x) else x
    )
    benchmarks_raw.loc[:, "corridor"] = benchmarks_raw["border"].map(
        lambda x: (
            "-".join(_bus_to_country(b) for b in x.split("-")) if pd.notna(x) else x
        )
    )

    return benchmarks_raw


def match_temporal_resolution(
    df: pd.DataFrame,
    snapshots: dict[str, str],
    model_col: str = MODEL_SOURCE,
    rfc_col: str = "TYNDP 2026 Scenarios Report",
) -> pd.DataFrame:
    """
    Match temporal resolution against reference data. Hourly time series from the rfc_col will be
    aggregated to match the temporal resolution of model_col.

    Parameters
    ----------
    df : pd.DataFrame
        DataFrame with MultiIndex containing snapshot timestamps and data columns.
    snapshots : dict[str, str]
        Dictionary defining the temporal range with 'start' and 'end' keys.
    model_col : str, default MODEL_SOURCE
        Column name for model values with potentially lower temporal resolution.
    rfc_col : str, default "TYNDP 2026 Scenarios Report"
        Column name for reference values with hourly temporal resolution.

    Returns
    -------
    pd.DataFrame
        Aggregated DataFrame where reference data temporal resolution matches model data.
    """

    def _get_idx(col: str) -> pd.Index:
        return df[col].dropna().index.unique("snapshot").sort_values()

    idx_agg = _get_idx(model_col)
    idx_full = _get_idx(rfc_col)
    period = pd.date_range(
        start=snapshots["start"],
        end=snapshots["end"],
        freq="h",
        inclusive=snapshots["inclusive"],
    )
    idx_full = idx_full[(idx_full >= str(period[0])) & (idx_full <= str(period[-1]))]

    aggregation_map = (
        pd.Series(idx_agg.rename("map"), index=idx_agg).reindex(idx_full).ffill()
    )
    df_map = df.join(aggregation_map, on="snapshot", how="left")
    df_map = df_map[df_map["map"].notna()]

    df_agg = (
        df_map.groupby(["carrier", "scenario", "year", "table", "map"])
        .mean()
        .rename_axis(index={"map": "snapshot"})
    )

    return df_agg


def _compute_smpe(df: pd.DataFrame, model_col: str, rfc_col: str, eps: float) -> float:
    """
    Calculate Symmetric Mean Percentage Error (sMPE).

    sMPE indicates the direction of the deviations between modeled scenarios
    and reference outcomes, showing if the output is overall overestimated or underestimated.

    Formula: sMPE = (1/n) * Σ[(ŷᵢ - yᵢ) / ((|ŷᵢ| + |yᵢ|)/2 + ε)]

    Reference
    ---------
    Wen et al. (2022), Applied Energy 325, 119906, Table 1
    """
    return (
        (df[model_col] - df[rfc_col])
        / ((df[model_col].abs() + df[rfc_col].abs()) / 2 + eps)
    ).mean()


def _compute_smape(df: pd.DataFrame, model_col: str, rfc_col: str, eps: float) -> float:
    """
    Calculate Symmetric Mean Absolute Percentage Error (sMAPE).

    sMAPE indicates the absolute magnitude of the deviations, avoiding the cancellation of negative and positive errors.

    Formula: sMAPE = (1/n) * Σ[|ŷᵢ - yᵢ| / ((|ŷᵢ| + |yᵢ|)/2 + ε)]

    Reference
    ---------
    Wen et al. (2022), Applied Energy 325, 119906, Table 1
    """
    return (
        (df[model_col] - df[rfc_col]).abs()
        / ((df[model_col].abs() + df[rfc_col].abs()) / 2 + eps)
    ).mean()


def _compute_smdape(
    df: pd.DataFrame, model_col: str, rfc_col: str, eps: float
) -> float:
    """
    Calculate Symmetric Median Absolute Percentage Error (sMdAPE).

    sMdAPE provides skewness information to complement sMAPE.

    Formula: sMdAPE = Median[|ŷᵢ - yᵢ| / ((|ŷᵢ| + |yᵢ|)/2 + ε)]

    Reference
    ---------
    Wen et al. (2022), Applied Energy 325, 119906, Table 1
    """
    return (
        (df[model_col] - df[rfc_col]).abs()
        / ((df[model_col].abs() + df[rfc_col].abs()) / 2 + eps)
    ).median()


def _compute_rmsle(df: pd.DataFrame, model_col: str, rfc_col: str, eps: float) -> float:
    """
    Calculate Root Mean Square Logarithmic Error (RMSLE).

    RMSLE is complementary to percentage errors since it shows the logarithmic
    deviation values instead of percentage ones.

    Formula: RMSLE = √[(1/n) * Σ[log(1 + ((ŷᵢ + ε) - (yᵢ + ε))/(yᵢ + ε))]²]

    Reference
    ---------
    Wen et al. (2022), Applied Energy 325, 119906, Table 1
    """
    return np.sqrt(
        (
            np.log(
                1 + ((df[model_col] + eps) - (df[rfc_col] + eps)) / (df[rfc_col] + eps)
            )
            ** 2
        ).mean()
    )


def _compute_growth_error(
    df: pd.DataFrame, table: str, model_col: str, rfc_col: str, eps: float
) -> float:
    """
    Calculate Growth Error.

    The growth error shows the error in temporal scale. This indicator is ignored for dynamic time series.

    Formula: Growth error = ĝₜ - gₜ, where gₜ = [ln(yₜ) - ln(yₜ₀)] / (t - t₀)

    Reference
    ---------
    Wen et al. (2022), Applied Energy 325, 119906, Table 1
    """
    if len(df) < 2:
        logger.debug(f"Insufficient data in {table} for growth error calculation")
        return np.nan

    # Sort by time to ensure proper chronological order
    df_sorted = df.sort_values("year")

    # Validate time span
    t0 = df_sorted.index.get_level_values("year")[0]
    t1 = df_sorted.index.get_level_values("year")[-1]
    time_span = t1 - t0

    if time_span == 0:
        logger.warning("Zero time span for growth error calculation")
        return np.nan

    # Calculate growth rates
    def _compute_growth_rate(values: pd.Series) -> float:
        y0 = max(values.iloc[0], eps)
        y1 = max(values.iloc[-1], eps)
        return (np.log(y1) - np.log(y0)) / time_span

    model_growth = _compute_growth_rate(df_sorted[model_col])
    rfc_growth = _compute_growth_rate(df_sorted[rfc_col])
    return model_growth - rfc_growth


def _compute_missing(df_na: pd.DataFrame, cols: str | list[str] = "carrier") -> int:
    """
    Calculate missing count by unique values of the specified column(s).

    Parameters
    ----------
    df_na : pd.DataFrame
        DataFrame containing rows with missing values.
    cols : str or list[str], optional
        Column(s) to use for deduplication when counting missing items.
        Default is "carrier".

    Returns
    -------
    int
        Number of unique missing entries.
    """
    if isinstance(cols, str):
        cols = [cols]
    return int(df_na.index.to_frame(index=False)[cols].drop_duplicates().shape[0])


def compute_all_indicators(
    df: pd.DataFrame,
    table: str,
    model_col: str = MODEL_SOURCE,
    rfc_col: str = "TYNDP 2026 Scenarios Report",
    eps: float = EPS,
    carrier: str = None,
    df_na: pd.DataFrame = pd.DataFrame(),
    cols_na: list[str] = ["carrier"],
    missing_name: str = "Missing buses",
) -> pd.DataFrame:
    """
    Compute all accuracy indicators for a given dataset.

    Parameters
    ----------
    df : pd.DataFrame
        DataFrame containing data for indicator calculations.
    table : str
        Benchmark metric to compute.
    model_col : str, default MODEL_SOURCE
        Column name for model/projected values (ŷᵢ).
    rfc_col : str, default "TYNDP 2026 Scenarios Report"
        Column name for reference/actual values (yᵢ).
    eps : float, default EPS
        Small value used when the denominator is zero.
    carrier : str, default None
        Name of the carrier for indicator calculation. If None, calculates overall table indicator.
    df_na : pd.DataFrame, default pd.DataFrame()
        DataFrame with missing values for missing carrier calculation.
    cols_na : list[str], default ["carrier"]
        Columns to consider when counting for missing items.
    missing_name : str, default "Missing buses"
        Column name to use to report missing buses.

    Returns
    -------
    pd.DataFrame
        DataFrame containing indicators, at carrier level if specified.
    """
    expected_cols = [model_col, rfc_col]
    if not sorted(df.columns.tolist()) == sorted(expected_cols):
        logger.warning(f"Expected columns {expected_cols}, got {df.columns.tolist()}")
        return pd.DataFrame()

    indicators = {
        "sMPE": _compute_smpe(df, model_col, rfc_col, eps),
        "sMAPE": _compute_smape(df, model_col, rfc_col, eps),
        "sMdAPE": _compute_smdape(df, model_col, rfc_col, eps),
        "RMSLE": _compute_rmsle(df, model_col, rfc_col, eps),
    }

    if "snapshot" not in df.index.names and carrier:
        indicators["Growth Error"] = _compute_growth_error(
            df, table, model_col, rfc_col, eps
        )
    elif "snapshot" not in df.index.names and not carrier:
        # Compute growth error on the total
        idx = [c for c in df.index.names if c != "carrier"]
        indicators["Growth Error"] = _compute_growth_error(
            df.groupby(by=idx).sum(), table, model_col, rfc_col, eps
        )

    # Exclude zero-valued rows when using dashboard outputs,
    # as zeros may denote absent data rather than true zero values
    if rfc_col == SOURCES_MAP["dashboard_out"]:
        df_na = df_na[(df_na[rfc_col] != 0) & (df_na[model_col] != 0)]
    missing_name = missing_name if "spatial" in cols_na else "Missing carriers"
    indicators[missing_name] = _compute_missing(df_na, cols=cols_na)

    if carrier:
        indicators = {(table, carrier): indicators}
        indicators = pd.DataFrame.from_dict(indicators, orient="index")
        indicators.rename_axis(["table", "carrier"], inplace=True)

    else:
        indicators = {table: indicators}
        indicators = pd.DataFrame.from_dict(indicators, orient="index")
        indicators.rename_axis("table", inplace=True)

    return indicators


def compute_indicators(
    df_raw: pd.DataFrame,
    table: str,
    snapshots: dict[str, str],
    options,
    rfc_col: str = "TYNDP 2026 Scenarios Report",
    carrier_col: str = "carrier",
    precision: int = 2,
    bus_col_name: str = "bus",
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Calculate accuracy indicators following Wen et al. (2022) methodology to assess model performance
    against reference data. The function expects paired columns representing workflow estimates
    and TYNDP reference values. The function computes both per-carrier and overall indicators.

    Hourly time series from the rfc_col will be aggregated to match the temporal resolution of model_col.

    Computes six key accuracy indicators:
    - Missing: Count of carriers dropped due to missing values
    - sMPE: Symmetric Mean Percentage Error (directional)
    - sMAPE: Symmetric Mean Absolute Percentage Error (magnitude)
    - sMdAPE: Symmetric Median Absolute Percentage Error (skewness)
    - RMSLE: Root Mean Square Logarithmic Error (logarithmic deviations)
    - Growth_Error: Growth Error (temporal analysis of transition rates)

    Reference: Wen, X., Jaxa-Rozen, M., Trutnevyte, E., 2022. Accuracy indicators for evaluating
    retrospective performance of energy system models. Applied Energy 325, 119906.
    https://doi.org/10.1016/j.apenergy.2022.119906

    Parameters
    ----------
    df_raw : pd.DataFrame
        DataFrame containing data for indicator calculations.
    table : str
        Benchmark metric to compute.
    snapshots : dict[str, str]
        Dictionary defining the temporal range with 'start' and 'end' keys.
    options : dict
        Full benchmarking configuration.
    rfc_col : str, default "TYNDP 2026 Scenarios Report"
        Name of the reference data source.
    carrier_col : str, default "carrier"
        Column name for carrier/technology grouping.
    precision: int, default 2
        Number of decimal places to round to.
    bus_col_name : str, default "bus"
        Bus column name.

    Returns
    -------
    pd.DataFrame
        DataFrame with per carriers accuracy indicators.
    pd.Series
        Series containing overall accuracy indicators.
    """
    opt = options["tables"][table]
    missing_name = "Missing countries" if bus_col_name != "bus" else "Missing buses"

    # Aggregate time-varying data to the given snapshots
    if opt["table_type"] == "time_series":
        df_agg = match_temporal_resolution(df_raw, snapshots)
    else:
        df_agg = df_raw

    mask = df_agg.isna().any(axis=1)
    df = df_agg[~mask]
    df_na = df_agg[mask]

    if df.empty:
        logger.warning(
            f"Skipping table {table}, no overlapping entries between sources."
        )
        return pd.DataFrame(), pd.DataFrame(
            [["NA", "NA"]],
            index=[table],
            columns=["Missing carriers", missing_name],
        )

    # Compute overall indicators of the table
    indicators = compute_all_indicators(
        df,
        table,
        rfc_col=rfc_col,
        df_na=df_na.query("spatial=='EU27'"),
        missing_name=missing_name,
    ).round(precision)

    # Compute per-carrier indicators
    df_carrier = pd.concat(
        [
            compute_all_indicators(
                df_c,
                table,
                carrier=carrier,
                rfc_col=rfc_col,
                df_na=df_na.query("carrier==@carrier"),
                cols_na=["carrier", "spatial"],
                missing_name=missing_name,
            )
            for carrier, df_c in df.groupby(level=carrier_col)
        ]
    )
    matching_carriers = set(df_carrier.index.get_level_values(carrier_col))
    missing_carriers = (
        set(df_na.index.get_level_values(carrier_col)) - matching_carriers
    )
    df_carrier_na = pd.DataFrame(
        [0] * len(missing_carriers),
        columns=[missing_name],
        index=[(table, carrier) for carrier in missing_carriers],
    )
    df_carrier = (
        pd.concat([df_carrier, df_carrier_na])
        .round(precision)
        .assign(reference=rfc_col)
    )

    # Add reference and missing buses to overall indicators
    if missing_name in df_carrier:
        indicators.loc[:, missing_name] = df_carrier[missing_name].max()
    indicators.loc[:, "reference"] = rfc_col

    return df_carrier, indicators


def get_bus_col_name(s: str, table: str):
    if s == "bus":
        bus_col_name = "border" if "crossborder" in table else s
    elif s == "country":
        bus_col_name = "corridor" if "crossborder" in table else s
    else:
        raise ValueError(f"Unknown bus column name {s}.")
    return bus_col_name


def compare_sources(
    table: str,
    benchmarks_raw: pd.DataFrame,
    snapshots: dict[str, str],
    options: dict,
    model_col: str = MODEL_SOURCE,
    bus_col_name: str = "bus",
) -> tuple[pd.DataFrame, pd.Series]:
    """
    Compare data sources for a specified table using accuracy indicators. The function expects
    paired columns representing workflow results estimates and TYNDP reference values.
    Results are written to CSV in output_dir.

    Parameters
    ----------
    table : str
        Benchmark metric to compute.
    benchmarks_raw : pd.DataFrame
        Combined DataFrame containing both Open-TYNDP and TYNDP reference data.
    snapshots : dict[str, str]
        Dictionary defining the temporal range with 'start' and 'end' keys.
    options : dict
        Full benchmarking configuration.
    model_col : str, default MODEL_SOURCE
        Column name for model values.
    bus_col_name : str, default "bus"
        Bus column name.

    Returns
    -------
    pd.DataFrame
        DataFrame containing original data with appended multi-value accuracy metric columns.
    pd.Series
        Series containing single-value accuracy metrics.
    """
    # Parameters
    opt = options["tables"][table]
    rfc_cols = [SOURCES_MAP.get(s, s) for s in opt["rfc_sources"]]
    rfc_source = rfc_cols[0]
    sources = [model_col, rfc_source]  # noqa: F841
    bus_col_name = get_bus_col_name(bus_col_name, table)

    # Clean data
    logger.debug(
        f"Making benchmark for {table} using {bus_col_name} using {rfc_source} and {model_col}"
    )
    benchmarks = benchmarks_raw.query("table==@table and source in @sources").dropna(
        how="all", axis=1
    )

    if bus_col_name == "bus":
        missing_bus_name = "Missing buses"
    elif bus_col_name == "country":
        missing_bus_name = "Missing countries"
    elif bus_col_name == "border":
        missing_bus_name = "Missing borders"
    elif bus_col_name == "corridor":
        missing_bus_name = "Missing corridors"
    else:
        raise ValueError(f"Unknown bus column name {bus_col_name}.")

    if benchmarks.empty:
        logger.warning(
            f"No data available for table '{table}' in {model_col} or TYNDP reference datasets"
        )
        return pd.DataFrame(), pd.DataFrame(
            [["NA", "NA"]],
            index=[table],
            columns=["Missing carriers", missing_bus_name],
        )

    benchmarks = benchmarks.assign(spatial=lambda df: df[bus_col_name]).drop(
        columns=["bus", "country", "border", "corridor"], errors="ignore"
    )
    op = "sum" if "price" not in table else "mean"
    benchmarks = (
        benchmarks.groupby([c for c in benchmarks.columns if c != "value"])
        .agg(op)
        .reset_index()
    )
    available_columns = [
        c for c in benchmarks.columns if c not in ["value", "source", "unit"]
    ]

    df = benchmarks.pivot_table(
        index=available_columns, values="value", columns="source", dropna=False
    ).dropna(how="all", axis=0)  # TODO Map Offshore data

    # Check if at least two sources are available to compare
    if len(df.columns) != 2:
        logger.warning(f"Skipping table {table}, need exactly two sources to compare.")
        return pd.DataFrame(), pd.DataFrame(
            [["NA", "NA"]],
            index=[table],
            columns=["Missing carriers", missing_bus_name],
        )

    # Compare sources
    df, indicators = compute_indicators(
        df, table, snapshots, options, rfc_col=rfc_source, bus_col_name=bus_col_name
    )

    return df, indicators


def compute_overall_accuracy(
    benchmarks_raw: pd.DataFrame,
    options: dict,
    bus_col_name: str = "bus",
    model_col: str = MODEL_SOURCE,
) -> pd.DataFrame:
    """
    Compute overall accuracy indicators for a specified benchmark table.

    Parameters
    ----------
    benchmarks_raw : pd.DataFrame
        Combined DataFrame containing both Open-TYNDP and TYNDP reference data.
    options : dict
        Full benchmarking configuration.
    bus_col_name : str, optional
        Bus column name. Default is "bus".
    model_col : str, optional
        Column name identifying Open-TYNDP model results. Default is MODEL_SOURCE.

    Returns
    -------
    pd.Series
        Series containing overall accuracy metrics.
    """
    logger.info("Making global benchmark using TYNDP reference data and Open-TYNDP")
    tables_series = [  # noqa: F841
        t for t, v in options["tables"].items() if v["table_type"] == "time_series"
    ]
    sources_map = {
        t: SOURCES_MAP.get(opt["rfc_sources"][0], opt["rfc_sources"][0])
        for t, opt in options["tables"].items()
    }

    df_global = benchmarks_raw.loc[
        benchmarks_raw.table.isin(sources_map)
        & (
            (benchmarks_raw.source == model_col)
            | (benchmarks_raw.source == benchmarks_raw.table.map(sources_map))
        )
    ]

    df_global = (
        df_global.query("table not in @tables_series")
        .dropna(how="all", axis=1)
        .pivot_table(
            index=["scenario", "year", "carrier", "table", bus_col_name],
            values="value",
            columns="source",
        )
        .query(
            f"`{SOURCES_MAP['dashboard_out']}` != 0"
        )  # Exclude zero-valued rows when using dashboard outputs, as zeros may denote absent data rather than true zero values
        .reset_index(level=3)
        .assign(
            reference=lambda df: df.apply(lambda r: r[sources_map[r.table]], axis=1)
        )
        .set_index("table", append=True)[[model_col, "reference"]]
    )
    mask = df_global.isna().any(axis=1)
    df = df_global[~mask]
    df_na = df_global[mask]
    indicator_total = compute_all_indicators(
        df, "Total (excl. time series)", df_na=df_na, rfc_col="reference"
    ).round(2)

    return indicator_total


def orchestrate_benchmark(
    bus_col_name: str,
    benchmarks_raw: pd.DataFrame,
    snapshots: dict[str, str],
    options: dict,
    output_dir: str,
    output_kpis: str,
    version: str,
    threads: int,
):
    logger.info(f"Computing benchmarks by {bus_col_name}")

    output_dir_bus_col = Path(output_dir, f"by_{bus_col_name}")
    output_dir_bus_col.mkdir(parents=True, exist_ok=True)

    tqdm_kwargs = {
        "ascii": False,
        "unit": " benchmark",
        "total": len(options["tables"]),
        "desc": "Computing benchmark",
    }

    func = partial(
        compare_sources,
        benchmarks_raw=benchmarks_raw,
        snapshots=snapshots,
        options=options,
        bus_col_name=bus_col_name,
    )

    with mp.Pool(processes=threads) as pool:
        results = list(tqdm(pool.imap(func, options["tables"].keys()), **tqdm_kwargs))
        benchmarks, indicators = zip(*results)

    # Combine and write all benchmark data
    for benchmark in benchmarks:
        if not benchmark.empty:
            table = benchmark.index.get_level_values(0)[0]
            benchmark_i = benchmark.loc[table].assign(version=version)
            benchmark_i.to_csv(
                Path(
                    output_dir_bus_col,
                    f"{table}_ws{snapshots['start'][:4]}_all_years.csv",
                )
            )

    # Compute global indicator
    indicators_total = compute_overall_accuracy(
        benchmarks_raw, options, bus_col_name=bus_col_name
    )

    indicators = pd.concat(
        [pd.concat(indicators).sort_index(), indicators_total]
    ).assign(version=version)
    indicators.to_csv(output_kpis)


if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake(
            "make_benchmark",
        )

    configure_logging(snakemake)
    set_scenario_config(snakemake)

    # Parameters
    options = snakemake.params["benchmarking"]
    scenario = "TYNDP " + snakemake.params["scenario"]
    snapshots = snakemake.params.snapshots
    benchmarks_fn = snakemake.input.benchmarks
    dashboard_data_fn = snakemake.input.dashboard_data
    results_fn = snakemake.input.results
    output_dir = snakemake.output.benchmarks
    threads = snakemake.threads

    # Load data
    benchmarks_raw = load_data(
        benchmarks_fn=benchmarks_fn,
        results_fn=results_fn,
        scenario=scenario,
        dashboard_data_fn=dashboard_data_fn,
        price_weighting=snakemake.params.price_weighting,
    )
    # The Pan-EU price is an average of the zones, not an additional zone
    benchmarks_raw = benchmarks_raw[benchmarks_raw.bus.ne("Pan-EU")]

    # Get version
    version = get_version()

    # Compute benchmarks
    for bus_col_name, output_kpis, enabled in [
        ("bus", snakemake.output.kpis_by_bus, options["spatial"]["by_bus"]),
        ("country", snakemake.output.kpis_by_country, options["spatial"]["by_country"]),
    ]:
        if enabled:
            orchestrate_benchmark(
                bus_col_name=bus_col_name,
                benchmarks_raw=benchmarks_raw,
                snapshots=snapshots,
                options=options,
                output_dir=output_dir,
                output_kpis=output_kpis,
                version=version,
                threads=threads,
            )
        else:
            pd.DataFrame().to_csv(output_kpis)
