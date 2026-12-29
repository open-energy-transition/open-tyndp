# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT

"""
Clean the TYNDP 2026 CBA market model outputs of the run's weather scenario.

Reads the yearly results, the cross-border statistics and the hourly generation, demand and
cross-border flows from the market model (MM) standard output file. Renames `UK` to `GB`.

The installed capacities of `Demand Side Response Explicit` and `Steam methane reformer`
carry a backstop offset of 1e5 MW. The offset is removed and kept as backstop capacity. The
backstop price per node is the highest hourly marginal cost of the hours the technology
generates beyond its installed capacity.

**Inputs**

- `Base Case CBA Simulations/NT {horizon}/MMStandardOutputFile_NT{horizon}_Plexos_WS{ws}_P0.xlsx`:
  MM standard output file from `retrieve_tyndp_2026`. A missing file raises an error

**Outputs**

- `resources/cba/market_outputs_{horizon}.csv`: Yearly results and cross-border statistics
  with the columns `sheet`, `output`, `node`, `technology` and `value`, including
  `Backstop capacity [MW]` and `Backstop price [EUR/MWh]` (`[MWH2]` and `[EUR/MWH2]` for SMR)
- `resources/cba/market_profiles_{horizon}.csv`: Hourly wind, solar and run-of-river
  generation per node, native demand per power and H2 node and flow per power border, with
  the columns `technology` and `node`
"""

import logging
from pathlib import Path

import pandas as pd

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
SHEETS = [*YEARLY_SHEETS, *CROSSBORDER_SHEETS, HOURLY_SHEET, H2_HOURLY_SHEET]
HEADER_ROW = 5
NAME_ROW = 10
HOURLY_FIRST_ROW = 13
COLUMNS = ["sheet", "output", "node", "technology", "value"]

AC_BACKSTOP_TECHNOLOGY = "Demand Side Response Explicit"
H2_BACKSTOP_TECHNOLOGY = "Steam methane reformer"
CAPACITY_OFFSET = 1e5
BACKSTOP_CAPACITY = "Backstop capacity"
BACKSTOP_PRICE = "Backstop price"
CAPACITY_UNITS = {"power": "MW", "hydrogen": "MWH2"}
PRICE_UNITS = {"power": "EUR/MWh", "hydrogen": "EUR/MWH2"}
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


def load_sheets(fn: Path) -> dict[str, pd.DataFrame]:
    """
    Read all sheets needed from an MM standard output file in one pass.

    Parameters
    ----------
    fn : Path
        MM standard output file.

    Returns
    -------
    dict[str, pd.DataFrame]
        Raw cell values per sheet name of `SHEETS`.
    """
    return pd.read_excel(fn, sheet_name=SHEETS, header=None, engine="calamine")


def load_yearly_sheet(raw: pd.DataFrame) -> pd.DataFrame:
    """
    Convert a yearly sheet into a long table.

    Parameters
    ----------
    raw : pd.DataFrame
        Raw yearly sheet with the nodes in row 5 and the output and technology in columns
        0 and 1.

    Returns
    -------
    pd.DataFrame
        Columns `output`, `technology`, `node` and `value`, without missing values.
    """
    body = raw.iloc[HEADER_ROW + 1 :]
    body.columns = ["output", "technology", *raw.iloc[HEADER_ROW, 2:]]
    body = body.loc[:, body.columns.notna()].drop(columns="PEMMDB Nr.", errors="ignore")
    body["output"] = body["output"].ffill().str.strip()
    body["technology"] = body["technology"].fillna("").astype(str).str.strip()
    long = body.melt(id_vars=["output", "technology"], var_name="node")
    long["value"] = pd.to_numeric(long["value"])
    return long.dropna(subset="value")


def load_crossborder_sheet(raw: pd.DataFrame) -> pd.DataFrame:
    """
    Convert the statistics of a cross-border sheet into a long table.

    Parameters
    ----------
    raw : pd.DataFrame
        Raw cross-border sheet with the statistics in rows 5 to 8 (label in column 1) and
        the borders in row 10.

    Returns
    -------
    pd.DataFrame
        Columns `output`, `node` (border), `value` and `technology` (empty), without
        missing values.
    """
    header = raw.iloc[HEADER_ROW : NAME_ROW - 1]
    stats = (
        header.iloc[:, 2:]
        .set_axis(header[1].str.strip().str.removesuffix(":"))
        .set_axis(raw.iloc[NAME_ROW, 2:], axis=1)
    )
    long = (
        stats.loc[:, stats.columns.notna()]
        .rename_axis(index="output", columns=None)
        .reset_index()
        .melt(id_vars="output", var_name="node")
    )
    long["value"] = pd.to_numeric(long["value"])
    return long.dropna(subset="value").assign(technology="")


def load_market_outputs(sheets: dict[str, pd.DataFrame]) -> pd.DataFrame:
    """
    Combine the yearly results and cross-border statistics and split off the backstops.

    Parameters
    ----------
    sheets : dict[str, pd.DataFrame]
        Raw sheets, see `load_sheets`.

    Returns
    -------
    pd.DataFrame
        Columns `COLUMNS`, with the capacity offsets as `Backstop capacity` rows.
    """
    tables = [
        load_yearly_sheet(sheets[sheet]).assign(sheet=name)
        for sheet, name in YEARLY_SHEETS.items()
    ] + [
        load_crossborder_sheet(sheets[sheet]).assign(sheet=name)
        for sheet, name in CROSSBORDER_SHEETS.items()
    ]
    df = pd.concat(tables, ignore_index=True)
    df["node"] = format_bz_names(df["node"].astype(str))
    offset = (
        df["technology"].isin([AC_BACKSTOP_TECHNOLOGY, H2_BACKSTOP_TECHNOLOGY])
        & df["output"].str.startswith("Installed Capacities")
        & df["value"].ge(CAPACITY_OFFSET)
    )
    df.loc[offset, "value"] -= CAPACITY_OFFSET
    logger.info(
        f"Moved the capacity offset of {CAPACITY_OFFSET / 1e3:.0f} GW (GWH2 for SMR) "
        f"of {offset.sum()} nodes to backstops"
    )
    backstops = df[offset].assign(
        output=lambda d: (
            f"{BACKSTOP_CAPACITY} [" + d["sheet"].map(CAPACITY_UNITS) + "]"
        ),
        value=CAPACITY_OFFSET,
    )
    return pd.concat([df, backstops], ignore_index=True)[COLUMNS]


def load_hourly_sheet(raw: pd.DataFrame, technologies: list[str]) -> pd.DataFrame:
    """
    Select the hourly values of `technologies` from an hourly sheet.

    Parameters
    ----------
    raw : pd.DataFrame
        Raw hourly sheet with the technology (unit in brackets) in row 10, the node in
        row 11 and the hours from row 13.
    technologies : list[str]
        Technologies to select, without unit.

    Returns
    -------
    pd.DataFrame
        Values per hour, with the columns `technology` and `node`.
    """
    technology = raw.iloc[NAME_ROW, 2:].astype(str).str.split("[").str[0].str.strip()
    selected = technology.index[technology.isin(technologies)]
    columns = pd.MultiIndex.from_arrays(
        [
            technology[selected],
            format_bz_names(raw.loc[NAME_ROW + 1, selected].astype(str)),
        ],
        names=["technology", "node"],
    )
    hours = pd.Index(raw.iloc[HOURLY_FIRST_ROW:, 0].astype(int), name="hour")
    body = raw.iloc[HOURLY_FIRST_ROW:][selected].apply(pd.to_numeric)
    return body.set_axis(columns, axis=1).set_axis(hours)


def backstop_prices(
    outputs: pd.DataFrame, hourly: pd.DataFrame, technology: str, sheet: str
) -> pd.DataFrame:
    """
    Derive the backstop price of `technology` per node.

    Parameters
    ----------
    outputs : pd.DataFrame
        Market outputs with the installed capacities, see `load_market_outputs`.
    hourly : pd.DataFrame
        Hourly generation of `technology` and marginal cost, see `load_hourly_sheet`.
    technology : str
        Backstop technology.
    sheet : str
        Sheet of `technology`, `power` or `hydrogen`.

    Returns
    -------
    pd.DataFrame
        Columns `COLUMNS`: the highest hourly marginal cost of the hours `technology`
        generates beyond its installed capacity, of the nodes where this happens.
    """
    capacity = outputs[
        outputs["sheet"].eq(sheet)
        & outputs["technology"].eq(technology)
        & outputs["output"].str.startswith("Installed Capacities")
    ].set_index("node")["value"]
    generation = hourly[technology].T.groupby(level="node").sum().T
    backstop = generation.gt(capacity.reindex(generation.columns, fill_value=0.0))
    price = hourly[MARGINAL_COST].where(backstop).max().dropna()
    df = price.rename("value").rename_axis("node").reset_index()
    output = f"{BACKSTOP_PRICE} [{PRICE_UNITS[sheet]}]"
    return df.assign(sheet=sheet, output=output, technology=technology)[COLUMNS]


def load_exchanges(raw: pd.DataFrame) -> pd.DataFrame:
    """
    Select the hourly flow per power border from the cross-border sheet.

    Parameters
    ----------
    raw : pd.DataFrame
        Raw `Crossborder exchanges` sheet with the borders in row 10 and the hours from
        row 11.

    Returns
    -------
    pd.DataFrame
        Flow (MW, positive from `{from}` to `{to}`) per hour, with the columns
        `technology` (`EXCHANGE_TECHNOLOGY`) and `node` (border).
    """
    borders = raw.iloc[NAME_ROW, 2:].dropna()
    columns = pd.MultiIndex.from_product(
        [[EXCHANGE_TECHNOLOGY], format_bz_names(borders.astype(str))],
        names=["technology", "node"],
    )
    hours = pd.Index(raw.iloc[NAME_ROW + 1 :, 0].astype(int), name="hour")
    body = raw.iloc[NAME_ROW + 1 :][borders.index].apply(pd.to_numeric)
    return body.set_axis(columns, axis=1).set_axis(hours)


def drop_all_zero(df: pd.DataFrame) -> pd.DataFrame:
    """
    Drop the columns without a non-zero value.

    Parameters
    ----------
    df : pd.DataFrame
        Hourly profiles.

    Returns
    -------
    pd.DataFrame
        `df` without all-zero columns.
    """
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
    sheets = load_sheets(fn)

    market_ac = load_hourly_sheet(
        sheets[HOURLY_SHEET],
        [*PROFILE_TECHNOLOGIES, AC_BACKSTOP_TECHNOLOGY, MARGINAL_COST, DEMAND],
    )
    market_h2 = load_hourly_sheet(
        sheets[H2_HOURLY_SHEET], [H2_BACKSTOP_TECHNOLOGY, MARGINAL_COST, DEMAND]
    )
    market_outputs = load_market_outputs(sheets)
    outputs = pd.concat(
        [
            market_outputs,
            backstop_prices(market_outputs, market_ac, AC_BACKSTOP_TECHNOLOGY, "power"),
            backstop_prices(
                market_outputs, market_h2, H2_BACKSTOP_TECHNOLOGY, "hydrogen"
            ),
        ],
        ignore_index=True,
    )

    generation = (
        market_ac[PROFILE_TECHNOLOGIES].T.groupby(level=["technology", "node"]).sum().T
    )
    exchanges = load_exchanges(sheets[EXCHANGE_SHEET])
    profiles = pd.concat(
        [generation, market_ac[[DEMAND]], market_h2[[DEMAND]], exchanges], axis=1
    ).pipe(drop_all_zero)
    logger.info(
        f"Read {len(outputs)} values and {profiles.shape[1]} hourly profiles from {fn}"
    )

    outputs.to_csv(snakemake.output.market_outputs, index=False)
    profiles.to_csv(snakemake.output.market_profiles)
