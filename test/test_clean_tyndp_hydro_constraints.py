# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from scripts._helpers import get_snapshots
from scripts.sb._helpers import get_tyndp_hydro_fn
from scripts.sb.clean_tyndp_hydro_constraints import (
    ENERGY_TABLE_COLUMNS,
    clean_hydro_constraints,
    read_hydro_constraints_file,
)

HORIZON = 2030
TECH_MAP = pd.Series(
    {"HOL": "hydro-phs", "HRI": "hydro-reservoir", "HRR": "hydro-ror"},
    name="open_tyndp_carrier",
)
NODES = pd.Index(["AT00", "ES00", "GB00", "FR00"])


def write_constraints(
    directory: Path, zone: str, code: str, index_name: str, columns: dict
) -> Path:
    n = 53 if index_name == "WEEK" else 365
    index = pd.RangeIndex(1, n + 1, name=index_name)
    df = pd.DataFrame({col: func(index) for col, func in columns.items()}, index=index)
    fn = get_tyndp_hydro_fn(directory, "Constraints", zone, code, HORIZON)
    fn.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(fn)
    return fn


@pytest.fixture
def constraints_dir(tmp_path: Path) -> Path:
    write_constraints(
        tmp_path,
        "AT00",
        "HOL",
        "WEEK",
        {
            "MAX_TURB": lambda w: w * 1.0,
            "MAX_PUMP": lambda w: w * 0.5,
            "MAX_RES": lambda w: 0.5 + w / 200,
            "MIN_RES": lambda w: w / 200,
        },
    )
    write_constraints(
        tmp_path,
        "UK00",
        "HRI",
        "WEEK",
        {"MAX_TURB_EN": lambda w: w * 2.0, "MIN_TURB_EN": lambda w: w * 0.1},
    )
    write_constraints(
        tmp_path,
        "ES00",
        "HRR",
        "DAY",
        {"MAX_TURB": lambda d: d / 10, "MIN_TURB": lambda d: d / 100},
    )
    return tmp_path


def run(
    constraints_dir: Path, start: str, end: str, drop_leap_day: bool = True
) -> tuple[pd.DataFrame, pd.DataFrame]:
    snapshots = {"start": start, "end": end, "inclusive": "left"}
    sns = get_snapshots(snapshots, drop_leap_day)
    return clean_hydro_constraints(
        constraints_dir, HORIZON, NODES, TECH_MAP, sns, drop_leap_day
    )


def test_hourly_constraints_full_year(constraints_dir: Path) -> None:
    hourly, _ = run(constraints_dir, "2013-01-01", "2014-01-01")

    assert hourly.shape == (8760, 6)
    assert hourly.columns.names == ["attribute", "carrier", "bus"]
    assert hourly.index.name == "snapshot"
    assert not hourly.isna().any().any()
    assert set(hourly.columns) == {
        ("max_pump", "hydro-phs", "AT00"),
        ("max_res", "hydro-phs", "AT00"),
        ("max_turb", "hydro-phs", "AT00"),
        ("min_res", "hydro-phs", "AT00"),
        ("max_turb", "hydro-ror", "ES00"),
        ("min_turb", "hydro-ror", "ES00"),
    }

    phs = hourly.xs(("hydro-phs", "AT00"), axis=1, level=["carrier", "bus"])
    assert phs.loc["2013-01-07 23:00", "max_turb"] == 1000.0
    assert phs.loc["2013-01-08 00:00", "max_turb"] == 2000.0
    assert phs.loc["2013-12-31 23:00", "max_pump"] == 53 * 500.0

    checkpoints = phs.index[phs.max_res.ne(1.0)]
    assert len(checkpoints) == 53
    assert checkpoints[:2].equals(
        pd.DatetimeIndex(["2013-01-07 23:00", "2013-01-14 23:00"], name="snapshot")
    )
    assert checkpoints[-1] == pd.Timestamp("2013-12-31 23:00")
    assert phs.loc[checkpoints[:2], "max_res"].tolist() == [0.505, 0.51]
    assert phs.loc[checkpoints[:2], "min_res"].tolist() == [0.005, 0.01]
    assert phs.min_res.drop(checkpoints).eq(0.0).all()

    ror = hourly.xs(("hydro-ror", "ES00"), axis=1, level=["carrier", "bus"])
    assert ror.loc["2013-03-01 05:00"].tolist() == [6000.0, 600.0]


def test_hourly_constraints_leap_year(constraints_dir: Path) -> None:
    hourly, energy = run(constraints_dir, "2012-01-01", "2013-01-01")
    phs = hourly.xs(("hydro-phs", "AT00"), axis=1, level=["carrier", "bus"])
    ror = hourly.xs(("hydro-ror", "ES00"), axis=1, level=["carrier", "bus"])

    assert len(hourly) == 8760
    assert ror.loc["2012-03-01 00:00", "max_turb"] == 6000.0
    assert ror.loc["2012-12-31 23:00", "max_turb"] == 36500.0
    assert phs.index[phs.max_res.ne(1.0)][8] == pd.Timestamp("2012-03-03 23:00")

    hours = energy.drop_duplicates("week").set_index("week").hours
    assert hours.sum() == 8760
    assert hours[[1, 9, 53]].tolist() == [168, 144, 48]


def test_hourly_constraints_partial_year(constraints_dir: Path) -> None:
    hourly, energy = run(constraints_dir, "2013-03-01 06:00", "2013-03-08")
    phs = hourly.xs(("hydro-phs", "AT00"), axis=1, level=["carrier", "bus"])
    ror = hourly.xs(("hydro-ror", "ES00"), axis=1, level=["carrier", "bus"])

    assert len(hourly) == 162
    assert ror.iloc[0].tolist() == [6000.0, 600.0]
    assert phs.index[phs.max_res.ne(1.0)].tolist() == [pd.Timestamp("2013-03-04 23:00")]
    assert phs.loc["2013-03-04 23:00", "max_res"] == 0.5 + 9 / 200
    assert energy.week.nunique() == 53


def test_energy_constraints(constraints_dir: Path) -> None:
    _, energy = run(constraints_dir, "2013-01-01", "2014-01-01")

    assert energy.columns.tolist() == ENERGY_TABLE_COLUMNS
    assert len(energy) == 2 * 53
    assert set(energy.bus) == {"GB00"}
    assert set(energy.carrier) == {"hydro-reservoir"}
    row = energy.set_index(["attribute", "week"]).loc[("max_turb_en", 53)]
    assert (row.value, row.hours) == (106000.0, 24)


def test_missing_columns(tmp_path: Path) -> None:
    write_constraints(tmp_path, "AT00", "HRI", "WEEK", {"MAX_TURB": lambda w: w})
    hourly, energy = run(tmp_path, "2013-01-01", "2013-01-08")

    assert hourly.columns.tolist() == [("max_turb", "hydro-reservoir", "AT00")]
    assert energy.empty
    assert energy.columns.tolist() == ENERGY_TABLE_COLUMNS


@pytest.mark.parametrize(
    ("index_name", "columns", "match"),
    [
        ("WEEK", {"MAX_FOO": lambda w: w}, "Unexpected columns"),
        ("DAY", {"MAX_RES": lambda d: np.ones(len(d))}, "Unexpected columns"),
        ("HOUR", {"MAX_TURB": lambda h: h}, "Unexpected index name"),
    ],
)
def test_read_hydro_constraints_file_raises(
    tmp_path: Path, index_name: str, columns: dict, match: str
) -> None:
    fn = write_constraints(tmp_path, "AT00", "HRI", index_name, columns)
    with pytest.raises(ValueError, match=match):
        read_hydro_constraints_file(fn)
