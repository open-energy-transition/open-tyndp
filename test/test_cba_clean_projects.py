# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT

import pandas as pd
import pytest

from scripts.cba.clean_projects import (
    apply_storage_project_corrections,
    build_storage_method_assignments,
)

BUSES = pd.Index(["EE00", "ITCA", "ITSI"])
HORIZONS = [2030, 2040]


@pytest.fixture
def projects() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "project_id": [1, 2],
            "project_name": ["a", "b"],
            "bus": ["EE00", "ITCA"],
            "e_nom_gwh": [15.0, 8.0],
        }
    )


def write_corrections(tmp_path, rows: list[tuple]) -> str:
    path = tmp_path / "corrections.csv"
    pd.DataFrame(
        rows, columns=["project_id", "planning_horizon", "field", "value", "note"]
    ).to_csv(path, index=False)
    return str(path)


@pytest.mark.parametrize(
    "rows, expected_e_nom, expected_bus",
    [
        ([], [15, 15, 8, 8], ["EE00", "EE00", "ITCA", "ITCA"]),
        (
            [(1, 2030, "e_nom_gwh", "6", ""), (1, 2035, "e_nom_gwh", "6", "")],
            [6, 15, 8, 8],
            ["EE00", "EE00", "ITCA", "ITCA"],
        ),
        (
            [(1, None, "e_nom_gwh", "10", ""), (1, 2040, "e_nom_gwh", "12", "")],
            [10, 12, 8, 8],
            ["EE00", "EE00", "ITCA", "ITCA"],
        ),
        (
            [(2, None, "bus", "ITSI", "")],
            [15, 15, 8, 8],
            ["EE00", "EE00", "ITSI", "ITSI"],
        ),
    ],
)
def test_storage_corrections_per_horizon(
    tmp_path, projects, rows, expected_e_nom, expected_bus
):
    result = apply_storage_project_corrections(
        projects, write_corrections(tmp_path, rows), BUSES, HORIZONS
    ).sort_values(["project_id", "planning_horizon"])

    assert result["planning_horizon"].tolist() == [2030, 2040, 2030, 2040]
    assert result["e_nom_gwh"].tolist() == expected_e_nom
    assert result["bus"].tolist() == expected_bus


@pytest.mark.parametrize(
    "rows",
    [
        [(1, None, "p_nom", "1", "")],
        [(3, None, "e_nom_gwh", "1", "")],
        [(1, 2030, "e_nom_gwh", "6", ""), (1, 2030, "e_nom_gwh", "7", "")],
        [(1, None, "bus", "XX00", "")],
    ],
)
def test_storage_corrections_invalid(tmp_path, projects, rows):
    with pytest.raises(ValueError):
        apply_storage_project_corrections(
            projects, write_corrections(tmp_path, rows), BUSES, HORIZONS
        )


def test_storage_methods_follow_horizons(tmp_path, projects):
    corrected = apply_storage_project_corrections(
        projects, write_corrections(tmp_path, []), BUSES, HORIZONS
    )

    methods = build_storage_method_assignments(corrected)

    assert len(methods) == len(projects) * len(HORIZONS)
    assert set(methods["method"]) == {"pint"}
    assert set(methods["planning_horizon"]) == set(HORIZONS)


def test_storage_stages_over_all_tyndp_horizons(tmp_path, projects):
    rows = [(1, 2030, "e_nom_gwh", "6", ""), (1, 2035, "e_nom_gwh", "6", "")]

    result = apply_storage_project_corrections(
        projects, write_corrections(tmp_path, rows), BUSES, [2030, 2035, 2040, 2050]
    ).query("project_id == 1")

    assert result.set_index("planning_horizon")["e_nom_gwh"].to_dict() == {
        2030: 6,
        2035: 6,
        2040: 15,
        2050: 15,
    }
