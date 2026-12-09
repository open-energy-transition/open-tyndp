# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT
"""
Builds nuclear availability profiles from the TYNDP 2026 TimeSeries Dashboards.

The hourly nuclear generation of each market node is normalized by its installed capacity
and resampled per window (daily or weekly), retaining the maximum availability factor per
window. This accounts for maintenance schedules and forced outages, which are not given in
the PEMMDB.

With the price mask, the maximum only covers hours in which the zonal price of the dashboard
exceeds the nuclear operating cost plus 1 EUR/MWh_e. A lower output in the other hours is a
price decision of the TYNDP market model, not an outage. A window without any remaining hour
takes the larger value of the nearest windows before and after it.

The profiles are derived from the weather scenario selected for the planning horizon in
``wscenarios_tyndp``.

Outputs
-------
- `resources/tyndp_nuclear_profiles/nuclear_p_max_pu_{horizon}.csv`: nuclear availability factor per bus and window, with an optional price mask.
"""

import logging
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from scripts._helpers import (
    configure_logging,
    get_snapshots,
    load_costs,
    set_scenario_config,
)
from scripts.sb._helpers import (
    CAPACITY_SHEET,
    NROWS_HEADER,
    convert_units,
    format_bz_names,
    get_dashboard_files,
    get_wscenario,
    parse_dashboard_header,
    parse_installed_capacity,
)

logger = logging.getLogger(__name__)

SRMC_MARGIN = 1.0  # EUR/MWh_e


def read_nuclear_availability(fn: Path) -> tuple[pd.DataFrame, pd.DataFrame] | None:
    """
    Read the hourly nuclear availability factors and zonal prices from a TYNDP TimeSeries Dashboard file.

    Parameters
    ----------
    fn : Path
        Path to the TimeSeries Dashboard file of one country.

    Returns
    -------
    tuple[pd.DataFrame, pd.DataFrame] | None
        Hourly nuclear generation normalized by installed capacity, and hourly zonal
        prices in EUR/MWh_e, both with the nuclear market nodes as columns. None if the
        country has no nuclear capacity.
    """
    with pd.ExcelFile(fn, engine="calamine") as file:
        capacity = (
            parse_installed_capacity(
                pd.read_excel(file, sheet_name=CAPACITY_SHEET, header=None)
            )
            .query("carrier == 'Nuclear' and sheet == 'E-Market' and value > 0")
            .pipe(convert_units)
            .set_index("bus")
            .value
        )
        if capacity.empty:
            return None
        df = pd.read_excel(file, sheet_name="E-Market", header=None)

    header = parse_dashboard_header(df)

    def read_hourly(carrier: str) -> pd.DataFrame:
        # Hourly values start after the header and the row of hour labels
        columns = header.query("carrier == @carrier")
        return (
            df.loc[NROWS_HEADER + 1 :, columns.index]
            .astype(float)
            .set_axis(columns.bus, axis=1)
        )

    generation = read_hourly("Nuclear")
    prices = read_hourly("Marginal Cost")

    shares = generation.div(capacity).clip(upper=1.0)  # clean rounding noise
    return shares, prices[generation.columns]


def nuclear_srmc(costs: pd.DataFrame) -> float:
    """
    Compute the short-run marginal cost of nuclear power plants.

    Uses the same terms as the nuclear generation in ``prepare_sector_network``: the
    uranium fuel cost in EUR/MWh_th divided by the efficiency, plus the variable O&M
    cost in EUR/MWh_e.

    Parameters
    ----------
    costs : pd.DataFrame
        Processed technology costs, indexed by technology.

    Returns
    -------
    float
        Short-run marginal cost in EUR/MWh_e.
    """
    return (
        costs.at["uranium", "fuel"] / costs.at["nuclear", "efficiency"]
        + costs.at["nuclear", "VOM"]
    )


def build_nuclear_availability(
    shares: pd.DataFrame,
    window: str,
    prices: pd.DataFrame | None = None,
    srmc: float | None = None,
) -> pd.DataFrame:
    """
    Build the nuclear availability factors as the maximum output share per window.

    Parameters
    ----------
    shares : pd.DataFrame
        Hourly nuclear output share of the installed capacity, with buses as columns.
    window : str
        Pandas resampling frequency of the window, e.g. "D" or "W".
    prices : pd.DataFrame | None, optional
        Hourly zonal prices in EUR/MWh_e, with the same buses as ``shares``. If given, only
        hours with a price above ``srmc`` plus ``SRMC_MARGIN`` enter the maximum, and a
        window without such hours takes the larger maximum of the nearest windows before
        and after it.
    srmc : float | None, optional
        Short-run marginal cost of nuclear in EUR/MWh_e. Required with ``prices``.

    Returns
    -------
    pd.DataFrame
        Hourly nuclear availability factors, with buses as columns.
    """
    if prices is not None:
        shares = shares.where(prices.gt(srmc + SRMC_MARGIN))

    peak = shares.resample(window).transform("max")
    availability = np.fmax(peak.ffill(), peak.bfill())

    masked = availability.columns[availability.isna().all()]
    if not masked.empty:
        logger.warning(
            f"No unmasked hour for nuclear buses {list(masked)}, setting their availability to 1"
        )
    return availability.fillna(1.0)


if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake(
            "build_tyndp_nuclear_profiles",
            horizon="2030",
            configfiles="config/config.tyndp.yaml",
            run="NT",
        )
    configure_logging(snakemake)
    set_scenario_config(snakemake)

    planning_horizon = int(snakemake.wildcards.horizon)
    wscenario = get_wscenario(snakemake.params.wscenarios, planning_horizon)
    year = get_snapshots(snakemake.params.snapshots)[0].year
    window = snakemake.params.nuclear_availability["window"]
    price_mask = snakemake.params.nuclear_availability["price_mask"]

    logger.info(
        f"Building nuclear availability profiles for {planning_horizon}, weather scenario WS{wscenario:03d}"
    )

    dashboard_files = get_dashboard_files(
        snakemake.input.dashboard_dir, planning_horizon, wscenario
    )
    with ProcessPoolExecutor(max_workers=snakemake.threads) as executor:
        results = [
            result
            for result in executor.map(read_nuclear_availability, dashboard_files)
            if result is not None
        ]

    # Dashboards cover 8760 hours without a year, hence align them to the snapshot year
    sns = get_snapshots(
        {"start": f"{year}-01-01", "end": f"{year + 1}-01-01", "inclusive": "left"},
        drop_leap_day=True,
    )

    shares, prices = (
        pd.concat(frames, axis=1).set_axis(sns).rename(columns=format_bz_names)
        for frames in zip(*results)
    )

    if price_mask:
        srmc = nuclear_srmc(load_costs(snakemake.input.costs))
        profiles = build_nuclear_availability(shares, window, prices, srmc)
    else:
        profiles = build_nuclear_availability(shares, window)

    profiles.rename_axis(index="snapshot", columns=None).sort_index(axis=1).to_csv(
        snakemake.output[0]
    )
