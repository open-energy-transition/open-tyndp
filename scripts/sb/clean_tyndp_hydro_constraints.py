# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT
"""
Loads and cleans the TYNDP 2026 hydro constraints for a given planning horizon.

Constraints are given per bidding zone and hydro technology, either weekly or
daily. Turbine power limits (``MAX_TURB``, ``MIN_TURB``) are converted from
GW to MW, reservoir levels (``MAX_RES``, ``MIN_RES``) are kept in p.u. of the
reservoir energy capacity and weekly turbine energy limits (``MAX_TURB_EN``,
``MIN_TURB_EN``) are converted from GWh to MWh.

Pump limits (``MAX_PUMP``) are dropped, as the TYNDP dispatch does not respect
them. Reservoir levels are dropped for a zone and technology where ``MIN_RES``
equals ``MAX_RES`` in every week, as such pinned levels are not met by the TYNDP
dispatch either.

Outputs
-------
- ``hydro_constraints_tyndp_{horizon}.csv``: hourly constraints with columns
  indexed by attribute, carrier and bus. Power limits are constant over their
  week or day. Reservoir levels hold the weekly value at the last hour of each
  week and 0 (``min_res``) or 1 (``max_res``) otherwise.
- ``hydro_constraints_energy_tyndp_{horizon}.csv``: weekly turbine energy limits
  in MWh per week with the number of hours of each week. Limits of the short
  week 53 are taken from week 52 and scaled by its share of a full week, since
  the TYNDP files are inconsistent for week 53: some hold limits already scaled
  to its length, others repeat the full-week values of week 52.
"""

import logging
from pathlib import Path

import pandas as pd

from scripts._helpers import configure_logging, get_snapshots, set_scenario_config
from scripts.sb._helpers import (
    check_snapshot_year,
    get_tyndp_hydro_fn,
    get_tyndp_week,
    load_hydro_tech_map,
    map_tyndp_to_snapshots,
    safe_planning_horizon,
)

logger = logging.getLogger(__name__)

POWER_COLUMNS = ["MAX_TURB", "MIN_TURB"]
DROPPED_COLUMNS = ["MAX_PUMP"]
RES_DEFAULTS = {"MIN_RES": 0.0, "MAX_RES": 1.0}
ENERGY_COLUMNS = ["MAX_TURB_EN", "MIN_TURB_EN"]
HOURS_PER_WEEK = 168
COLUMN_LEVELS = ["attribute", "carrier", "bus"]
ENERGY_TABLE_COLUMNS = ["bus", "carrier", "week", "hours", "attribute", "value"]


def read_hydro_constraints_file(fn: Path) -> pd.DataFrame:
    df = pd.read_csv(fn, index_col=0)
    allowed = {
        "WEEK": [*POWER_COLUMNS, *DROPPED_COLUMNS, *RES_DEFAULTS, *ENERGY_COLUMNS],
        "DAY": [*POWER_COLUMNS, *DROPPED_COLUMNS],
    }
    if df.index.name not in allowed:
        raise ValueError(f"Unexpected index name '{df.index.name}' in {fn}.")
    unknown = df.columns.difference(allowed[df.index.name])
    if not unknown.empty:
        raise ValueError(f"Unexpected columns {list(unknown)} in {fn}.")
    dropped = df.columns.intersection(DROPPED_COLUMNS)
    if {*RES_DEFAULTS} <= {*df.columns} and df.MIN_RES.eq(df.MAX_RES).all():
        logger.info(f"Dropping reservoir levels pinned to MIN_RES == MAX_RES in {fn}.")
        dropped = dropped.union(list(RES_DEFAULTS))
    return df.drop(columns=dropped)


def get_hourly_constraints(
    df: pd.DataFrame, sns: pd.DatetimeIndex, full_year: pd.DatetimeIndex
) -> pd.DataFrame:
    power = df[df.columns.intersection(POWER_COLUMNS)].mul(1e3)
    hourly = map_tyndp_to_snapshots(power, sns)

    checkpoints = full_year.to_series().groupby(get_tyndp_week(full_year)).last()
    checkpoints = checkpoints[checkpoints.isin(sns)]
    for col in df.columns.intersection(list(RES_DEFAULTS)):
        hourly[col] = RES_DEFAULTS[col]
        hourly.loc[checkpoints.values, col] = df.loc[checkpoints.index, col].values

    if hourly.isna().any().any():
        raise ValueError("Missing hydro constraint values for some snapshots.")
    return hourly.rename(columns=str.lower).rename_axis("snapshot")


def get_energy_constraints(
    df: pd.DataFrame, full_year: pd.DatetimeIndex
) -> pd.DataFrame:
    hours = get_tyndp_week(full_year).value_counts().rename("hours")
    energy = df[df.columns.intersection(ENERGY_COLUMNS)]
    energy.loc[53] = energy.loc[52]
    return (
        energy.mul(1e3)
        .rename(columns=str.lower)
        .rename_axis(index="week", columns="attribute")
        .stack()
        .rename("value")
        .reset_index()
        .merge(hours, left_on="week", right_index=True, validate="many_to_one")
        .assign(value=lambda df: df.value * df.hours / HOURS_PER_WEEK)
    )


def clean_hydro_constraints(
    hydro_dir: Path,
    planning_horizon: int,
    nodes: pd.Index,
    tech_map: pd.Series,
    sns: pd.DatetimeIndex,
    drop_leap_day: bool,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    year = sns[0].year
    period = {"start": f"{year}-01-01", "end": f"{year + 1}-01-01", "inclusive": "left"}
    full_year = get_snapshots(period, drop_leap_day=drop_leap_day)

    hourly = []
    energy = []
    for node in nodes:
        for code, carrier in tech_map.items():
            fn = get_tyndp_hydro_fn(
                hydro_dir, "Constraints", node, code, planning_horizon
            )
            if not fn.is_file():
                continue
            df = read_hydro_constraints_file(fn)
            if df.columns.empty:
                continue
            node_hourly = get_hourly_constraints(df, sns, full_year)
            node_hourly.columns = pd.MultiIndex.from_product(
                [node_hourly.columns, [carrier], [node]], names=COLUMN_LEVELS
            )
            hourly.append(node_hourly)
            energy.append(
                get_energy_constraints(df, full_year).assign(bus=node, carrier=carrier)
            )

    hourly_df = pd.concat(hourly, axis=1).sort_index(axis=1)
    energy_df = pd.concat(energy, ignore_index=True)[ENERGY_TABLE_COLUMNS]
    return hourly_df, energy_df


if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake(
            "clean_tyndp_hydro_constraints",
            horizon=2030,
            configfiles="config/test/config.tyndp.yaml",
        )
    configure_logging(snakemake)
    set_scenario_config(snakemake)

    drop_leap_day = snakemake.params.drop_leap_day
    sns = get_snapshots(snakemake.params.snapshots, drop_leap_day)
    check_snapshot_year(sns[0].year, drop_leap_day, data_type="hydro constraints")

    planning_horizon = safe_planning_horizon(
        snakemake.wildcards.horizon,
        available_years=snakemake.params.available_years,
        source="TYNDP hydro constraints",
    )

    tech_map = load_hydro_tech_map(snakemake.input.carrier_mapping)
    nodes = pd.read_csv(snakemake.input.busmap, index_col=0).index

    hourly, energy = clean_hydro_constraints(
        Path(snakemake.input.hydro_inflows_dir),
        planning_horizon,
        nodes,
        tech_map,
        sns,
        drop_leap_day,
    )

    hourly.to_csv(snakemake.output.hydro_constraints_tyndp)
    energy.to_csv(snakemake.output.hydro_constraints_energy_tyndp, index=False)
