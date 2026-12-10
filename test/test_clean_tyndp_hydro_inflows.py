# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT

import pandas as pd
import pytest

from scripts.sb.clean_tyndp_hydro_inflows import read_hydro_inflows_file


@pytest.mark.parametrize(
    ("sns", "expected"),
    [
        (["2013-01-01 00:00", "2013-01-01 01:00"], [1.0, 1.0]),
        (
            ["2013-03-01 12:00", "2013-03-04 23:00", "2013-03-05 00:00"],
            [9.0, 9.0, 10.0],
        ),
    ],
)
def test_read_hydro_inflows_file_fills_partial_first_week(tmp_path, sns, expected):
    folder = tmp_path / "Hydro Inflows" / "2030"
    folder.mkdir(parents=True)
    pd.DataFrame(
        {"WEEK": range(1, 54), "WS001": [168.0 * w for w in range(1, 54)]}
    ).to_csv(folder / "CZ00_Hydro_Inflows_HRI_2030.csv", index=False)
    inflow = read_hydro_inflows_file(
        "CZ00", str(tmp_path), 1, 2030, "HRI", pd.DatetimeIndex(sns)
    )

    assert inflow.to_numpy() == pytest.approx(expected)
