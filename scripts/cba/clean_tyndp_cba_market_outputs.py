# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT

"""
Extract the yearly results of the TYNDP 2026 CBA market model into a tidy table.

The market model (MM) standard output file of a planning horizon and weather scenario holds
hourly sheets of several hundred MB. Only the yearly sheets (`Yearly Outputs`, `Yearly H2
Outputs`) and the header rows of the cross-border sheets (`Crossborder exchanges`,
`Crossborder H2 exchanges`) are read, in read-only mode. The hourly generation of the
profile-driven technologies (wind, solar and run-of-river) is read from the sheet `Hourly Market
Data`, summed per technology and node. Node names follow the model convention (`UK` becomes
`GB`). The capacities of `Demand Side Response Explicit` and `Steam
methane reformer` that carry an offset of 1e5 are corrected.

**Inputs**

- `Base Case CBA Simulations/`: TYNDP 2026 CBA market outputs from `retrieve_tyndp_2026`. The
  file `NT {horizon}/MMStandardOutputFile_NT{horizon}_Plexos_WS{ws}_P0.xlsx` of the run's planning
  horizon and weather scenario is read. Without this file, the table is empty

**Outputs**

- `resources/cba/market_outputs_{horizon}.csv`: Long table with the columns `sheet`
  (`power`, `hydrogen`, `crossborder power`, `crossborder hydrogen`), `output` (e.g.
  `Installed Capacities [MW]`, or `Max [MW]` for cross-border sheets), `node` (node, or
  border `{from}->{to}`), `technology` (empty if not applicable) and `value`
- `resources/cba/market_profiles_{horizon}.csv`: Hourly generation (MW) per MM hour (`hour`,
  from 1) of the columns `technology` and `node`, without all-zero columns
"""

import logging
from collections.abc import Iterator
from pathlib import Path

import pandas as pd
from openpyxl import load_workbook

from scripts._helpers import configure_logging, set_scenario_config
from scripts.sb._helpers import format_bz_names

logger = logging.getLogger(__name__)

YEARLY_SHEETS = {"Yearly Outputs": "power", "Yearly H2 Outputs": "hydrogen"}
CROSSBORDER_SHEETS = {
    "Crossborder exchanges": "crossborder power",
    "Crossborder H2 exchanges": "crossborder hydrogen",
}
HEADER_ROW = 5
CROSSBORDER_NAME_ROW = 10
OFFSET_TECHNOLOGIES = ["Demand Side Response Explicit", "Steam methane reformer"]
COLUMNS = ["sheet", "output", "node", "technology", "value"]
CAPACITY_OFFSET = 1e5
HOURLY_SHEET = "Hourly Market Data"
HOURLY_HEADER_ROW = 10
PROFILE_TECHNOLOGIES = [
    "Wind Onshore",
    "Wind Offshore",
    "Solar (Photovoltaic)",
    "Solar (Thermal)",
    "Run-of-River",
]


def read_yearly_sheet(rows: Iterator[tuple]) -> pd.DataFrame:
    """
    Read a yearly sheet into a long table.

    Parameters
    ----------
    rows : Iterator[tuple]
        Cell values of the sheet, row by row. Rows 0-4 are metadata, row 5 holds the
        node names from column 2 on, column 0 the output type and column 1 the technology.

    Returns
    -------
    pd.DataFrame
        Columns `output`, `node`, `technology` and `value`, without empty values.
    """
    rows = list(rows)
    nodes = rows[HEADER_ROW][2:]
    body = pd.DataFrame(rows[HEADER_ROW + 1 :])
    body = body.set_axis(["output", "technology", *nodes], axis=1)
    body = body.loc[:, body.columns.notna()].drop(columns="PEMMDB Nr.", errors="ignore")
    body["output"] = body["output"].ffill().str.strip()
    body["technology"] = body["technology"].fillna("").astype(str).str.strip()
    long = body.melt(id_vars=["output", "technology"], var_name="node")
    long["value"] = pd.to_numeric(long["value"])
    return long.dropna(subset="value")


def read_crossborder_sheet(rows: Iterator[tuple]) -> pd.DataFrame:
    """
    Read the statistics in the header of a cross-border sheet into a long table.

    Parameters
    ----------
    rows : Iterator[tuple]
        Cell values of the first 11 rows of the sheet. Rows 5-8 hold the statistics
        (label in column 1, e.g. `Max [MW]:`), row 10 the border names from column 2 on.

    Returns
    -------
    pd.DataFrame
        Columns `output`, `node` (border), `technology` (empty) and `value`.
    """
    rows = list(rows)
    header = rows[HEADER_ROW : CROSSBORDER_NAME_ROW - 1]
    labels = [row[1].strip().removesuffix(":") for row in header]
    stats = pd.DataFrame([row[2:] for row in header], index=labels)
    stats.columns = rows[CROSSBORDER_NAME_ROW][2:]
    stats = stats.loc[:, stats.columns.notna()]
    long = (
        stats.rename_axis("output")
        .reset_index()
        .melt(id_vars="output", var_name="node")
    )
    long["value"] = pd.to_numeric(long["value"]).fillna(0.0)
    return long.assign(technology="")


def read_hourly_generation(fn: str) -> pd.DataFrame:
    """
    Read the hourly generation of the `PROFILE_TECHNOLOGIES` of an MM standard output file.

    Parameters
    ----------
    fn : str
        Path to the MM standard output file.

    Returns
    -------
    pd.DataFrame
        Generation (MW) per MM hour, with the columns `technology` and `node`, without
        all-zero columns.
    """
    raw = pd.read_excel(
        fn,
        sheet_name=HOURLY_SHEET,
        header=None,
        skiprows=HOURLY_HEADER_ROW,
        engine="calamine",
    )
    technology = raw.iloc[0, 2:].str.removesuffix(" [MW]")
    selected = technology.index[technology.isin(PROFILE_TECHNOLOGIES)]
    columns = pd.MultiIndex.from_arrays(
        [technology[selected], format_bz_names(raw.loc[1, selected].astype(str))],
        names=["technology", "node"],
    )
    body = raw.loc[3:, selected].apply(pd.to_numeric).fillna(0.0)
    body = body.set_axis(columns, axis=1).set_axis(
        pd.Index(raw.loc[3:, 0].astype(int), name="hour")
    )
    body = body.T.groupby(level=["technology", "node"]).sum().T
    return body.loc[:, body.sum().gt(0)]


def read_market_outputs(fn: str) -> pd.DataFrame:
    """
    Read the yearly results and cross-border statistics of an MM standard output file.

    Parameters
    ----------
    fn : str
        Path to the MM standard output file.

    Returns
    -------
    pd.DataFrame
        Columns `sheet`, `output`, `node`, `technology` and `value`, see module docstring.
    """
    wb = load_workbook(fn, read_only=True, data_only=True)
    tables = [
        read_yearly_sheet(wb[sheet].iter_rows(values_only=True)).assign(sheet=name)
        for sheet, name in YEARLY_SHEETS.items()
    ]
    tables += [
        read_crossborder_sheet(
            wb[sheet].iter_rows(max_row=CROSSBORDER_NAME_ROW + 1, values_only=True)
        ).assign(sheet=name)
        for sheet, name in CROSSBORDER_SHEETS.items()
    ]
    wb.close()

    df = pd.concat(tables, ignore_index=True)
    df["node"] = format_bz_names(df["node"].astype(str))
    offset = (
        df["technology"].isin(OFFSET_TECHNOLOGIES)
        & df["output"].str.startswith("Installed Capacities")
        & df["value"].ge(CAPACITY_OFFSET)
    )
    df.loc[offset, "value"] -= CAPACITY_OFFSET
    logger.info(
        f"Removed the capacity offset of {CAPACITY_OFFSET} at {offset.sum()} values"
    )
    return df[COLUMNS]


if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake(
            "clean_tyndp_cba_market_outputs",
            run="NT/2040/ws065",
            configfiles=["config/config.tyndp.yaml"],
            horizon="2040",
        )

    configure_logging(snakemake)
    set_scenario_config(snakemake)

    horizon = snakemake.wildcards.horizon
    fn = (
        Path(snakemake.input.market_outputs)
        / f"NT {horizon}"
        / f"MMStandardOutputFile_NT{horizon}_Plexos_WS{snakemake.params.wscenario:03d}_P0.xlsx"
    )
    if fn.exists():
        df = read_market_outputs(fn)
        hourly = read_hourly_generation(fn)
        logger.info(
            f"Read {len(df)} values and {hourly.shape[1]} hourly profiles from {fn}"
        )
    else:
        df = pd.DataFrame(columns=COLUMNS)
        hourly = pd.DataFrame(index=pd.Index([], name="hour"))
        logger.warning(f"No market model outputs {fn}: no market model corrections")
    df.to_csv(snakemake.output.market_outputs, index=False)
    hourly.to_csv(snakemake.output.market_profiles)
