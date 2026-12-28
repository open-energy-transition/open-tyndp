# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT

"""
Extract the results of the TYNDP 2026 CBA market model into tidy tables.

The market model (MM) standard output file of a planning horizon and weather scenario holds
hourly sheets of several hundred MB. The yearly sheets (`Yearly Outputs`, `Yearly H2
Outputs`) and the header rows of the cross-border sheets (`Crossborder exchanges`,
`Crossborder H2 exchanges`) are read in read-only mode. The hourly sheets `Hourly Market
Data`, `Hourly H2 Data` and `Crossborder exchanges` provide the hourly generation of the
profile-driven technologies (wind, solar and run-of-river), the hourly native demand per
power and H2 node and the hourly flow per power border. Node names follow the model
convention (`UK` becomes `GB`).

The installed capacities of `Demand Side Response Explicit` and `Steam methane reformer`
carry an offset of 1e5 MW. The offset is a backstop that the MM dispatches beyond the
installed capacity. It is removed from the capacity and kept as `Backstop capacity [MW]`
(MWH2 for SMR) per node. The backstop price per node is the highest hourly marginal cost of
the hours the technology runs at the node.

**Inputs**

- `Base Case CBA Simulations/`: TYNDP 2026 CBA market outputs from `retrieve_tyndp_2026`. The
  file `NT {horizon}/MMStandardOutputFile_NT{horizon}_Plexos_WS{ws}_P0.xlsx` of the run's
  planning horizon and weather scenario is read. A missing file raises an error

**Outputs**

- `resources/cba/market_outputs_{horizon}.csv`: Long table with the columns `sheet`
  (`power`, `hydrogen`, `crossborder power`, `crossborder hydrogen`), `output` (e.g.
  `Installed Capacities [MW]`, or `Max [MW]` for cross-border sheets), `node` (node, or
  border `{from}->{to}`), `technology` (empty if not applicable) and `value`, without
  missing values. The backstops are the outputs `Backstop capacity [MW]` and `Backstop price
  [EUR/MWh]` (per MWhH2 for SMR)
- `resources/cba/market_profiles_{horizon}.csv`: Hourly generation (MW) per MM hour (`hour`,
  from 1) of the columns `technology` and `node`, the hourly native demand (technology
  `Demand`, MW or MWH2) per power and H2 node, and the hourly flow (MW) of each power border
  (technology `Crossborder exchange`, node `{from}->{to}`), without all-zero columns
"""

import logging
from collections.abc import Iterable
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
HOURLY_SHEET = "Hourly Market Data"
H2_HOURLY_SHEET = "Hourly H2 Data"
EXCHANGE_SHEET = "Crossborder exchanges"
HEADER_ROW = 5
CROSSBORDER_NAME_ROW = 10
HOURLY_HEADER_ROW = 10
COLUMNS = ["sheet", "output", "node", "technology", "value"]

AC_BACKSTOP_TECHNOLOGY = "Demand Side Response Explicit"
H2_BACKSTOP_TECHNOLOGY = "Steam methane reformer"
CAPACITY_OFFSET = 1e5
BACKSTOP_CAPACITY = "Backstop capacity [MW]"
BACKSTOP_PRICE = "Backstop price [EUR/MWh]"
MARGINAL_COST = "Marginal Cost"
DEMAND = "Demand"
EXCHANGE_TECHNOLOGY = "Crossborder exchange"
PROFILE_TECHNOLOGIES = [
    "Wind Onshore",
    "Wind Offshore",
    "Solar (Photovoltaic)",
    "Solar (Thermal)",
    "Run-of-River",
]


def read_yearly_sheet(rows: Iterable[tuple]) -> pd.DataFrame:
    """Read a yearly sheet (nodes in row 5, output and technology in columns 0 and 1) into a long table."""
    rows = list(rows)
    body = pd.DataFrame(rows[HEADER_ROW + 1 :])
    body.columns = ["output", "technology", *rows[HEADER_ROW][2:]]
    body = body.loc[:, body.columns.notna()].drop(columns="PEMMDB Nr.", errors="ignore")
    body["output"] = body["output"].ffill().str.strip()
    body["technology"] = body["technology"].fillna("").astype(str).str.strip()
    long = body.melt(id_vars=["output", "technology"], var_name="node")
    long["value"] = pd.to_numeric(long["value"])
    return long.dropna(subset="value")


def read_crossborder_sheet(rows: Iterable[tuple]) -> pd.DataFrame:
    """Read the statistics (rows 5-8, label in column 1) per border (row 10) of a cross-border sheet into a long table."""
    rows = list(rows)
    header = rows[HEADER_ROW : CROSSBORDER_NAME_ROW - 1]
    stats = pd.DataFrame(
        [row[2:] for row in header],
        index=pd.Index([row[1].strip().removesuffix(":") for row in header]),
        columns=rows[CROSSBORDER_NAME_ROW][2:],
    )
    long = (
        stats.loc[:, stats.columns.notna()]
        .rename_axis("output")
        .reset_index()
        .melt(id_vars="output", var_name="node")
    )
    long["value"] = pd.to_numeric(long["value"])
    return long.dropna(subset="value").assign(technology="")


def read_market_outputs(fn: Path) -> pd.DataFrame:
    """Read the yearly results and cross-border statistics of an MM standard output file, with the capacity offsets as backstops."""
    wb = load_workbook(fn, read_only=True, data_only=True)
    tables = [
        read_yearly_sheet(wb[sheet].iter_rows(values_only=True)).assign(sheet=name)
        for sheet, name in YEARLY_SHEETS.items()
    ] + [
        read_crossborder_sheet(
            wb[sheet].iter_rows(max_row=CROSSBORDER_NAME_ROW + 1, values_only=True)
        ).assign(sheet=name)
        for sheet, name in CROSSBORDER_SHEETS.items()
    ]
    wb.close()

    df = pd.concat(tables, ignore_index=True)
    df["node"] = format_bz_names(df["node"].astype(str))
    offset = (
        df["technology"].isin([AC_BACKSTOP_TECHNOLOGY, H2_BACKSTOP_TECHNOLOGY])
        & df["output"].str.startswith("Installed Capacities")
        & df["value"].ge(CAPACITY_OFFSET)
    )
    df.loc[offset, "value"] -= CAPACITY_OFFSET
    logger.info(
        f"Removed the capacity offset of {CAPACITY_OFFSET} at {offset.sum()} values"
    )
    backstops = df[offset].assign(output=BACKSTOP_CAPACITY, value=CAPACITY_OFFSET)
    return pd.concat([df, backstops], ignore_index=True)[COLUMNS]


def read_hourly_sheet(fn: Path, sheet: str, technologies: list[str]) -> pd.DataFrame:
    """Read the hourly values of `technologies` (row 10, unit in brackets) per node (row 11) of an hourly sheet."""
    raw = pd.read_excel(
        fn, sheet_name=sheet, header=None, skiprows=HOURLY_HEADER_ROW, engine="calamine"
    )
    technology = raw.iloc[0, 2:].astype(str).str.split("[").str[0].str.strip()
    selected = technology.index[technology.isin(technologies)]
    columns = pd.MultiIndex.from_arrays(
        [technology[selected], format_bz_names(raw.loc[1, selected].astype(str))],
        names=["technology", "node"],
    )
    hours = pd.Index(raw.loc[3:, 0].astype(int), name="hour")
    return (
        raw.loc[3:, selected]
        .apply(pd.to_numeric)
        .set_axis(columns, axis=1)
        .set_axis(hours)
    )


def read_exchanges(fn: Path) -> pd.DataFrame:
    """Read the hourly flow (MW, positive from `{from}` to `{to}`) per power border."""
    raw = pd.read_excel(
        fn,
        sheet_name=EXCHANGE_SHEET,
        header=None,
        skiprows=CROSSBORDER_NAME_ROW,
        engine="calamine",
    )
    borders = raw.iloc[0, 2:].dropna()
    columns = pd.MultiIndex.from_product(
        [[EXCHANGE_TECHNOLOGY], format_bz_names(borders.astype(str))],
        names=["technology", "node"],
    )
    hours = pd.Index(raw.loc[1:, 0].astype(int), name="hour")
    return (
        raw.loc[1:, borders.index]
        .apply(pd.to_numeric)
        .set_axis(columns, axis=1)
        .set_axis(hours)
    )


def backstop_prices(hourly: pd.DataFrame, technology: str, sheet: str) -> pd.DataFrame:
    """Return the highest hourly marginal cost (EUR/MWh) of the hours `technology` runs, per node where it runs."""
    price = hourly[MARGINAL_COST].where(hourly[technology].gt(0)).max().dropna()
    df = price.rename("value").rename_axis("node").reset_index()
    return df.assign(sheet=sheet, output=BACKSTOP_PRICE, technology=technology)[COLUMNS]


def drop_all_zero(df: pd.DataFrame) -> pd.DataFrame:
    """Drop the columns without a non-zero value."""
    return df.loc[:, df.abs().sum().gt(0)]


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

    market = read_hourly_sheet(
        fn,
        HOURLY_SHEET,
        [*PROFILE_TECHNOLOGIES, AC_BACKSTOP_TECHNOLOGY, MARGINAL_COST, DEMAND],
    )
    h2 = read_hourly_sheet(
        fn, H2_HOURLY_SHEET, [H2_BACKSTOP_TECHNOLOGY, MARGINAL_COST, DEMAND]
    )
    df = pd.concat(
        [
            read_market_outputs(fn),
            backstop_prices(market, AC_BACKSTOP_TECHNOLOGY, "power"),
            backstop_prices(h2, H2_BACKSTOP_TECHNOLOGY, "hydrogen"),
        ],
        ignore_index=True,
    )
    generation = (
        market[PROFILE_TECHNOLOGIES].T.groupby(level=["technology", "node"]).sum().T
    )
    profiles = pd.concat(
        [generation, market[[DEMAND]], h2[[DEMAND]], read_exchanges(fn)], axis=1
    ).pipe(drop_all_zero)
    logger.info(
        f"Read {len(df)} values and {profiles.shape[1]} hourly profiles from {fn}"
    )

    df.to_csv(snakemake.output.market_outputs, index=False)
    profiles.to_csv(snakemake.output.market_profiles)
