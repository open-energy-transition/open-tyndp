# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT
"""
Loads and cleans the available hydro inflow data from TYNDP data bundle for a given

* weather scenario,
* planning horizon,
* hydro technology.

Input data for TYNDP 2026 comes from PECD v4.2.

Outputs
-------
Cleaned csv file with hourly hydro inflow time series in MW per region.
If no inflow data exists for a technology, the output contains zero inflows for all nodes.
"""

import logging
import multiprocessing as mp
from functools import partial

import pandas as pd
from tqdm import tqdm

from scripts._helpers import configure_logging, get_snapshots, set_scenario_config
from scripts.sb._helpers import (
    check_snapshot_year,
    format_bz_names,
    get_tyndp_hydro_fn,
    get_wscenario,
    map_tyndp_to_snapshots,
    safe_planning_horizon,
)

logger = logging.getLogger(__name__)


def read_hydro_inflows_file(
    node: str,
    hydro_inflows_dir: str,
    wscenario: int,
    planning_horizon: int,
    hydro_tech: str,
    sns: pd.DatetimeIndex,
) -> pd.Series | None:
    fn = get_tyndp_hydro_fn(
        hydro_inflows_dir, "Inflows", node, hydro_tech, planning_horizon
    )
    if not fn.is_file():
        return None

    inflow_tech = pd.read_csv(fn, index_col=0)[f"WS{wscenario:03d}"]
    hours = 24 * 7 if inflow_tech.index.name == "WEEK" else 24
    return map_tyndp_to_snapshots(inflow_tech, sns).div(hours).rename(node)


if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake(
            "clean_tyndp_hydro_inflows",
            horizon=2030,
            tech="HRR",
            run="test-NT/2030/ws003",
            configfiles="config/test/config.tyndp.yaml",
        )
    configure_logging(snakemake)
    set_scenario_config(snakemake)

    sns = get_snapshots(snakemake.params.snapshots, snakemake.params.drop_leap_day)
    check_snapshot_year(
        sns[0].year, snakemake.params.drop_leap_day, data_type="hydro inflow"
    )

    # Planning year
    planning_horizon = safe_planning_horizon(
        snakemake.wildcards.horizon,
        available_years=snakemake.params.available_years,
        source="PECD hydro inflow",
    )

    wscenario = snakemake.params.wscenario

    # Parameters
    onshore_buses = pd.read_csv(snakemake.input.busmap, index_col=0)
    nodes = onshore_buses.index
    hydro_inflows_dir = snakemake.input.hydro_inflows_dir
    hydro_tech = snakemake.wildcards.tech

    # Load and prep inflow data
    tqdm_kwargs = {
        "ascii": False,
        "unit": " nodes",
        "total": len(nodes),
        "desc": "Loading TYNDP hydro inflows data",
    }

    func = partial(
        read_hydro_inflows_file,
        hydro_inflows_dir=hydro_inflows_dir,
        wscenario=wscenario,
        planning_horizon=planning_horizon,
        hydro_tech=hydro_tech,
        sns=sns,
    )

    with mp.Pool(processes=snakemake.threads) as pool:
        inflows = list(tqdm(pool.imap(func, nodes), **tqdm_kwargs))

    inflows_df = (
        pd.concat([pd.DataFrame(index=sns), *inflows], axis=1)
        .reindex(
            nodes,
            axis=1,
        )  # include missing node data with empty columns
        .fillna(0.0)  # fill missing data with zero values
    )

    inflows_df.to_csv(snakemake.output.hydro_inflows_tyndp)
