# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT

import numpy as np
import pandas as pd
import pypsa
import pytest
import xarray as xr

from scripts.prepare_sector_network import (
    HYDRO_STORE_TECHS,
    _add_hydro_constraints,
    _add_hydro_store_capacities,
    add_hydro_tyndp,
    set_temporal_aggregation,
)

NODES = ["AT00", "DE00"]
PHS_EFFICIENCY = 0.81
TECHS = ["hydro-ror", *HYDRO_STORE_TECHS]


@pytest.fixture
def costs() -> pd.DataFrame:
    return pd.DataFrame(
        {"capital_cost": [10.0, 20.0, 30.0], "efficiency": [1.0, 1.0, PHS_EFFICIENCY]},
        index=["ror", "hydro", "PHS"],
    )


def make_network(costs: pd.DataFrame, periods: int = 4) -> pypsa.Network:
    n = pypsa.Network()
    n.set_snapshots(pd.date_range("2009-01-01", periods=periods, freq="h"))
    n.add("Bus", NODES, carrier="AC", location=NODES)
    add_hydro_tyndp(n, costs, TECHS)
    return n


@pytest.fixture
def network(costs: pd.DataFrame) -> pypsa.Network:
    n = make_network(costs)
    n.generators["p_nom"] = 100.0
    n.links["p_nom"] = 100.0
    n.stores["e_nom"] = 1000.0
    n.generators_t.p_max_pu["AT00 hydro-ror"] = [0.2, 0.5, 0.8, 1.0]
    return n


def make_constraints(
    n: pypsa.Network, values: dict[tuple[str, str, str], list[float]]
) -> pd.DataFrame:
    columns = pd.MultiIndex.from_tuples(
        list(values), names=["attribute", "carrier", "bus"]
    )
    return pd.DataFrame(np.array(list(values.values())).T, n.snapshots, columns)


@pytest.mark.parametrize(
    ("tech", "has_pump", "has_inflows", "turbine_efficiency", "capital_cost"),
    [
        ("hydro-pondage", False, True, 1.0, 20.0),
        ("hydro-reservoir", False, True, 1.0, 20.0),
        ("hydro-phs", True, True, 0.9, 30.0),
        ("hydro-phs-pure", True, False, 0.9, 30.0),
    ],
)
def test_add_hydro_tyndp_store_components(
    costs, tech, has_pump, has_inflows, turbine_efficiency, capital_cost
):
    n = make_network(costs)
    names = pd.Index(NODES) + f" {tech}"

    assert n.buses.loc[names, "carrier"].eq(tech).all()
    assert n.buses.loc[names, "location"].tolist() == NODES
    assert n.stores.loc[names, "bus"].tolist() == names.tolist()
    assert n.stores.loc[names, "e_cyclic"].all()

    turbine = n.links.loc[names + "-turbine"]
    assert turbine.carrier.eq(f"{tech}-turbine").all()
    assert turbine.bus0.tolist() == names.tolist()
    assert turbine.bus1.tolist() == NODES
    assert turbine.efficiency.to_numpy() == pytest.approx(turbine_efficiency)
    assert turbine.capital_cost.eq(capital_cost).all()

    assert names.isin(n.storage_units.index).sum() == 0
    assert (names + "-pump").isin(n.links.index).all() == has_pump
    assert (names + "-inflows").isin(n.generators.index).all() == has_inflows
    if has_inflows:
        assert n.generators.loc[names + "-inflows", "bus"].tolist() == names.tolist()


@pytest.mark.parametrize("tech", HYDRO_STORE_TECHS)
def test_add_hydro_store_capacities(costs, tech):
    n = make_network(costs)
    pemmdb_capacities = pd.DataFrame(
        {
            "carrier": tech,
            "unit": ["MW", "MW", "MWh"],
            "p_nom": [90.0, -50.0, 0.0],
            "e_nom": [0.0, 0.0, 800.0],
            "open_tyndp_type": [f"{tech}-turbine", f"{tech}-pump", f"{tech}-reservoir"],
        },
        index=pd.Index(["AT00"] * 3, name="bus"),
    )
    inflows = np.array([[[10.0, 20.0, 40.0, 0.0], [0.0, 0.0, 0.0, 0.0]]])
    inflows_t = xr.Dataset(
        {"profile": (("hydro_tech", "bus", "time"), inflows)},
        coords={"hydro_tech": [tech], "bus": NODES, "time": n.snapshots.to_numpy()},
    )

    _add_hydro_store_capacities(n, pemmdb_capacities, inflows_t, tech)

    turbine = n.links.loc[f"AT00 {tech}-turbine"]
    assert turbine.p_nom * turbine.efficiency == pytest.approx(90.0)
    assert n.stores.loc[[f"AT00 {tech}", f"DE00 {tech}"], "e_nom"].tolist() == [
        800.0,
        0.0,
    ]
    if f"AT00 {tech}-pump" in n.links.index:
        assert n.links.at[f"AT00 {tech}-pump", "p_nom"] == 50.0
    inflow_gen = f"AT00 {tech}-inflows"
    if inflow_gen in n.generators.index:
        assert n.generators.at[inflow_gen, "p_nom"] == 40.0
        assert n.generators.at[f"DE00 {tech}-inflows", "p_nom"] == 0.0
        assert n.generators_t.p_max_pu[inflow_gen].tolist() == [0.25, 0.5, 1.0, 0.0]


@pytest.mark.parametrize(
    ("key", "values", "component", "name", "attr", "expected"),
    [
        (
            ("max_turb", "hydro-reservoir", "AT00"),
            [50.0, 100.0, 200.0, 0.0],
            "Link",
            "AT00 hydro-reservoir-turbine",
            "p_max_pu",
            [0.5, 1.0, 1.0, 0.0],
        ),
        (
            ("max_turb", "hydro-phs", "AT00"),
            [45.0, 90.0, 180.0, 0.0],
            "Link",
            "AT00 hydro-phs-turbine",
            "p_max_pu",
            [0.5, 1.0, 1.0, 0.0],
        ),
        (
            ("max_turb", "hydro-ror", "AT00"),
            [30.0, 30.0, 30.0, 30.0],
            "Generator",
            "AT00 hydro-ror",
            "p_max_pu",
            [0.2, 0.3, 0.3, 0.3],
        ),
        (
            ("max_pump", "hydro-phs", "AT00"),
            [50.0, 100.0, 200.0, 0.0],
            "Link",
            "AT00 hydro-phs-pump",
            "p_max_pu",
            [0.5, 1.0, 1.0, 0.0],
        ),
        (
            ("min_turb", "hydro-pondage", "AT00"),
            [0.0, 20.0, 50.0, 100.0],
            "Link",
            "AT00 hydro-pondage-turbine",
            "p_min_pu",
            [0.0, 0.2, 0.5, 1.0],
        ),
        (
            ("min_turb", "hydro-ror", "AT00"),
            [10.0, 10.0, 10.0, 10.0],
            "Generator",
            "AT00 hydro-ror",
            "p_min_pu",
            [0.1, 0.1, 0.1, 0.1],
        ),
        (
            ("min_res", "hydro-reservoir", "AT00"),
            [0.0, 0.0, 0.0, 0.3],
            "Store",
            "AT00 hydro-reservoir",
            "e_min_pu",
            [0.0, 0.0, 0.0, 0.3],
        ),
        (
            ("max_res", "hydro-phs", "DE00"),
            [1.0, 1.0, 1.0, 0.7],
            "Store",
            "DE00 hydro-phs",
            "e_max_pu",
            [1.0, 1.0, 1.0, 0.7],
        ),
    ],
)
def test_add_hydro_constraints_mapping(
    network, key, values, component, name, attr, expected
):
    _add_hydro_constraints(network, make_constraints(network, {key: values}))

    profile = network.components[component].dynamic[attr]
    assert profile.columns.tolist().count(name) == 1
    assert profile[name].to_numpy() == pytest.approx(expected)


def test_add_hydro_constraints_clips_min_turb(network):
    constraints = make_constraints(
        network,
        {
            ("max_turb", "hydro-reservoir", "AT00"): [50.0, 50.0, 50.0, 50.0],
            ("min_turb", "hydro-reservoir", "AT00"): [20.0, 60.0, 80.0, 0.0],
            ("min_turb", "hydro-ror", "AT00"): [40.0, 40.0, 40.0, 40.0],
        },
    )

    _add_hydro_constraints(network, constraints)

    p_min_pu = network.generators_t.p_min_pu["AT00 hydro-ror"]
    assert p_min_pu.to_numpy() == pytest.approx([0.2, 0.4, 0.4, 0.4])
    p_min_pu = network.links_t.p_min_pu["AT00 hydro-reservoir-turbine"]
    assert p_min_pu.to_numpy() == pytest.approx([0.2, 0.5, 0.5, 0.0])


def test_add_hydro_constraints_ignores_missing_components(network):
    network.remove("Link", "DE00 hydro-reservoir-turbine")
    network.remove("Store", "DE00 hydro-reservoir")
    constraints = make_constraints(
        network,
        {
            ("max_turb", "hydro-reservoir", "DE00"): [50.0] * 4,
            ("max_res", "hydro-reservoir", "DE00"): [0.5] * 4,
            ("max_pump", "hydro-reservoir", "AT00"): [50.0] * 4,
        },
    )

    _add_hydro_constraints(network, constraints)

    assert network.links_t.p_max_pu.empty
    assert network.stores_t.e_max_pu.empty


def test_weekly_reservoir_bounds_survive_temporal_averaging(costs, tmp_path):
    hours = 2 * 168
    n = make_network(costs, periods=hours)
    n.stores["e_nom"] = 1000.0
    checkpoints = [167, 335]
    min_res = np.zeros(hours)
    max_res = np.ones(hours)
    min_res[checkpoints] = [0.3, 0.4]
    max_res[checkpoints] = [0.8, 0.9]
    _add_hydro_constraints(
        n,
        make_constraints(
            n,
            {
                ("min_res", "hydro-reservoir", "AT00"): min_res,
                ("max_res", "hydro-reservoir", "AT00"): max_res,
            },
        ),
    )
    weightings_fn = tmp_path / "snapshot_weightings.csv"
    pd.DataFrame(
        168.0, n.snapshots[::168], ["objective", "stores", "generators"]
    ).to_csv(weightings_fn)

    m = set_temporal_aggregation(
        n,
        {"averaging": "168h", "segmentation": False, "representative": False},
        weightings_fn,
    )

    store = "AT00 hydro-reservoir"
    assert m.stores_t.e_min_pu[store].tolist() == [0.3, 0.4]
    assert m.stores_t.e_max_pu[store].tolist() == [0.8, 0.9]
