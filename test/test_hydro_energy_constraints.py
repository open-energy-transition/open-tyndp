# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT

import pandas as pd
import pypsa
import pytest

from scripts.sb._helpers import get_tyndp_week
from scripts.solve_network import add_hydro_energy_constraints

TURBINE = "AC hydro-reservoir-turbine"
COLUMNS = ["bus", "carrier", "week", "hours", "attribute", "value"]


def energy_limits(*rows: tuple) -> pd.DataFrame:
    return pd.DataFrame(
        [("AC", "hydro-reservoir", *row) for row in rows], columns=COLUMNS
    )


def weekly_output(n: pypsa.Network, snapshots: pd.DatetimeIndex) -> pd.Series:
    weights = n.snapshot_weightings.generators.loc[snapshots]
    output = -n.links_t.p1.loc[snapshots, TURBINE] * weights
    return output.groupby(get_tyndp_week(snapshots)).sum()


def coarsen(n: pypsa.Network, freq: str, periods: int) -> pd.DatetimeIndex:
    snapshots = pd.date_range("2013-01-01", periods=periods, freq=freq)
    n.set_snapshots(snapshots)
    n.snapshot_weightings.loc[:, :] = pd.Timedelta(freq) / pd.Timedelta("1h")
    return snapshots


def solve(n: pypsa.Network, snapshots: pd.DatetimeIndex, limits: pd.DataFrame) -> None:
    status, _ = n.optimize(
        snapshots=snapshots,
        solver_name="highs",
        extra_functionality=lambda n, sns: add_hydro_energy_constraints(n, sns, limits),
    )
    assert status == "ok"


@pytest.fixture
def hydro_network() -> pypsa.Network:
    n = pypsa.Network()
    n.set_snapshots(pd.date_range("2013-01-01", periods=18 * 24, freq="h"))
    n.add("Bus", "AC")
    n.add("Bus", "AC hydro-reservoir", carrier="hydro-reservoir")
    n.add(
        "Store",
        "AC hydro-reservoir",
        bus="AC hydro-reservoir",
        carrier="hydro-reservoir",
        e_nom=1e5,
        e_initial=1e4,
    )
    n.add(
        "Link",
        TURBINE,
        bus0="AC hydro-reservoir",
        bus1="AC",
        carrier="hydro-reservoir-turbine",
        p_nom=20.0,
        efficiency=0.5,
        marginal_cost=10.0,
    )
    n.add(
        "Generator",
        "AC hydro-reservoir-inflows",
        bus="AC hydro-reservoir",
        carrier="hydro-reservoir-inflows",
        p_nom=1.0,
    )
    n.add("Load", "load", bus="AC", p_set=5.0)
    n.add("Generator", "backup", bus="AC", p_nom=100.0, marginal_cost=100.0)
    return n


@pytest.mark.parametrize(
    ("turbine_cost", "limits", "expected"),
    [
        (10.0, energy_limits((1, 168, "max_turb_en", 500.0)), {1: 500.0, 2: 840.0}),
        (200.0, energy_limits((1, 168, "min_turb_en", 300.0)), {1: 300.0, 2: 0.0}),
        (10.0, energy_limits((3, 168, "max_turb_en", 10.0)), {3: 480.0}),
        (
            10.0,
            energy_limits((1, 168, "max_turb_en", 10.0)).assign(bus="XX"),
            {1: 840.0},
        ),
        (10.0, energy_limits(), {1: 840.0, 2: 840.0, 3: 480.0}),
    ],
    ids=["max-binds", "min-binds", "partial-week-skipped", "missing-link", "empty"],
)
def test_weekly_energy_limits(
    hydro_network: pypsa.Network,
    turbine_cost: float,
    limits: pd.DataFrame,
    expected: dict[int, float],
) -> None:
    hydro_network.links.loc[TURBINE, "marginal_cost"] = turbine_cost
    solve(hydro_network, hydro_network.snapshots, limits)

    output = weekly_output(hydro_network, hydro_network.snapshots)
    assert output[list(expected)].to_dict() == pytest.approx(expected)


def test_weekly_resolution_keeps_week_53(hydro_network: pypsa.Network) -> None:
    snapshots = coarsen(hydro_network, "7D", 53)
    hydro_network.snapshot_weightings.loc[snapshots[-1], :] = 24.0
    hydro_network.stores.loc[:, ["e_nom", "e_initial"]] = 1e6
    limits = energy_limits(
        (1, 168, "max_turb_en", 500.0), (53, 24, "max_turb_en", 100.0)
    )

    solve(hydro_network, snapshots, limits)

    output = weekly_output(hydro_network, snapshots)
    assert output[[1, 2, 53]].to_dict() == pytest.approx(
        {1: 500.0, 2: 840.0, 53: 100.0}
    )


def test_raises_if_resolution_splits_weeks(hydro_network: pypsa.Network) -> None:
    snapshots = coarsen(hydro_network, "48h", 9)

    limits = energy_limits((1, 168, "max_turb_en", 500.0))

    with pytest.raises(ValueError, match=r"exceed the hours of TYNDP weeks \[1\]"):
        solve(hydro_network, snapshots, limits)
