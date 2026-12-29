# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT
"""
This script computes the benchmark statistics from the optimised network,
and the hourly EU27 load-weighted electricity and hydrogen prices.
"""

import logging
from typing import Literal

import country_converter as coco
import numpy as np
import pandas as pd
import pypsa
from tqdm import tqdm

from scripts._helpers import (
    configure_logging,
    set_scenario_config,
)
from scripts.sb._helpers import (
    ENERGY_UNITS,
    MODEL_SOURCE,
    POWER_UNITS,
    PRICE_UNITS,
    load_weighted_price,
    normalize_direction,
    price_load_table,
)

logger = logging.getLogger(__name__)

pypsa.options.params.statistics.nice_names = False
pypsa.options.params.statistics.drop_zero = False

HYBRID_HEAT_CARRIERS = ["CH4 hybrid heat", "H2 hybrid heat"]
HYBRID_HEAT_PUMPS = ["CH4 hybrid air heat pump", "H2 hybrid air heat pump"]
MARKET_ZONES = {"AC": "onshore", "H2": "Z2"}


def add_benchmarking_mappings(
    carrier_mapping_fn: str, tables: dict, group_tyndp_conventionals: bool = False
) -> None:
    """
    Load benchmarking mappings from the carrier mapping file and apply them
    to the `mapping` configuration dictionary of each table.

    Parameters
    ----------
    carrier_mapping_fn : str
        Path to csv file with carrier mapping.
    tables : dict
        Dictionary defining the benchmarking tables. When the `mapping_col` key is
        defined in the configuration, the loaded carrier mapping will be added to
        the dictionary with the `mapping` key.
    group_tyndp_conventionals : bool, default False
        Whether TYNDP technologies are grouped to their `open_tyndp_type`.
        These group names then take precedence over the names in `open_tyndp_index` and `open_tyndp_carrier`.

    Returns
    -------
    None
        Modifies the tables dictionary in place by adding the mapping for each table.
    """
    tech_map = pd.read_csv(carrier_mapping_fn)
    for table, table_opts in tables.items():
        col = table_opts.get("mapping_col")
        if col is None:
            continue
        if col not in tech_map.columns:
            logger.warning(
                f"No existing mapping for table {table} in 'tyndp_technology_map.csv'."
            )
            continue
        if group_tyndp_conventionals:
            id_cols = ["open_tyndp_type", "open_tyndp_index", "open_tyndp_carrier"]
        else:
            id_cols = ["open_tyndp_index", "open_tyndp_carrier"]
        table_opts["mapping"] = (
            tech_map[id_cols + [col]]
            .assign(open_tyndp=lambda x: x[id_cols].bfill(axis=1).iloc[:, 0])
            .dropna(subset=["open_tyndp", col])
            .set_index("open_tyndp")[col]
            .to_dict()
        )


def remove_last_day(sws: pd.Series, nhours: int = 24) -> pd.Series:
    """
    Remove the last day from snapshots to ensure exactly 52 weeks of data.

    Parameters
    ----------
    sws : pd.Series
        Snapshot weightings.
    nhours : int, default 24
        Number of hours to consider.

    Returns
    -------
    pd.Series
        Snapshot weightings with the last day zeroed out.
    """
    sws = sws.copy()

    remaining_hours = sws.iloc[::-1].cumsum() - nhours
    sws[remaining_hours < 0] = 0
    last_i = remaining_hours[remaining_hours >= 0].index[0]
    sws.loc[last_i] = remaining_hours.loc[last_i]

    return sws


def compute_model_eu27_prices(n: pypsa.Network, eu27: list[str]) -> pd.DataFrame:
    """
    Compute the hourly EU27 load-weighted prices.

    The marginal prices of the EU27 buses in ``MARKET_ZONES`` are weighted by
    their positive load. Snapshots with zero weight are dropped.

    Parameters
    ----------
    n : pypsa.Network
        Optimised network.
    eu27 : list[str]
        List of EU27 country codes.

    Returns
    -------
    pd.DataFrame
        Hourly EU27 load-weighted price per carrier and the snapshot weightings.
    """
    is_market = n.buses.category == n.buses.carrier.map(MARKET_ZONES)
    buses = n.buses[n.buses.country.isin(eu27) & is_market]
    loads = n.loads[n.loads.bus.isin(buses.index)]
    load = n.loads_t.p[loads.index].T.groupby(loads.bus).sum().T.clip(lower=0)
    price = n.buses_t.marginal_price[load.columns]
    prices = load_weighted_price(price, load, buses.carrier)

    prices = prices[list(MARKET_ZONES)].assign(weight=n.snapshot_weightings.generators)

    return prices[prices.weight > 0]


def assign_bus_carrier(s: pd.Series, n: pypsa.Network, bus_carrier: str) -> pd.Series:
    """
    Replace the carrier of all assets on buses with the given bus carrier by the bus carrier.

    This groups e.g. all generators on SRES buses under one benchmark carrier,
    independent of their technology names.

    Parameters
    ----------
    s : pd.Series
        Statistics indexed by (at least) "bus" and "carrier".
    n : pypsa.Network
        Optimised network.
    bus_carrier : str
        Bus carrier whose assets are relabelled.

    Returns
    -------
    pd.Series
        Statistics with relabelled carrier level.
    """
    idx = s.index.to_frame(index=False)
    on_bus = idx.bus.map(n.buses.carrier).eq(bus_carrier)
    idx["carrier"] = idx.carrier.where(~on_bus, bus_carrier)
    return s.set_axis(pd.MultiIndex.from_frame(idx))


def get_h2_imports(n: pypsa.Network) -> pd.Series:
    """
    Net H2 imports from import buses, attributed to the receiving bus.

    Imports are the net flows on links connecting a bus with category "import"
    to a non-import bus. Flows from import buses with "H2 import LH2" generators
    are labelled "H2 import LH2", all others "H2 import Pipeline".

    Parameters
    ----------
    n : pypsa.Network
        Optimised network.

    Returns
    -------
    pd.Series
        Net imported energy indexed by receiving bus and import carrier.
    """
    import_buses = n.buses.index[n.buses.category.eq("import")]
    from_import = n.links.bus0.isin(import_buses)
    links = n.links[from_import != n.links.bus1.isin(import_buses)]
    origin = links.bus0.where(from_import[links.index], links.bus1)

    balance = n.statistics.energy_balance(
        comps="Link",
        bus_carrier="H2",
        groupby=["name", "bus"],
        aggregate_across_components=True,
    )
    name = balance.index.get_level_values("name")
    bus = balance.index.get_level_values("bus")
    balance = balance[name.isin(links.index) & ~bus.isin(import_buses)]

    lh2_buses = n.generators.bus[n.generators.carrier.eq("H2 import LH2")]
    balance_origin = balance.index.get_level_values("name").map(origin)
    carrier = pd.Index(
        np.where(
            balance_origin.isin(lh2_buses),
            "H2 import LH2",
            "H2 import Pipeline",
        ),
        name="carrier",
    )

    return balance.groupby([balance.index.get_level_values("bus"), carrier]).sum()


def get_synfuel_supply(
    n: pypsa.Network,
    synfuels: dict[str, str],
    unit: Literal["MWh_H2", "MWh_fuel"] = "MWh_H2",
) -> pd.Series:
    """
    Extract the domestic production and imports of the TYNDP synthetic fuels.

    Parameters
    ----------
    n : pypsa.Network
        Optimised network.
    synfuels : dict[str, str]
        Fossil carrier substituted by each synthetic fuel.
    unit : {"MWh_H2", "MWh_fuel"}, default "MWh_H2"
        Define the output unit: H2-equivalent or synthetic fuel.

    Returns
    -------
    pd.Series
        Supplied energy indexed by fuel and carrier of the production and import links.
    """
    fuels = pd.Index(list(synfuels)).intersection(n.buses.carrier)
    if fuels.empty:
        return pd.Series(
            dtype=float,
            index=pd.MultiIndex.from_tuples([], names=["fuel", "carrier"]),
        )

    supply = n.statistics.supply(
        comps="Link",
        bus_carrier=fuels.tolist(),
        groupby=["bus_carrier", "carrier"],
        aggregate_across_components=True,
    ).rename_axis(index={"bus_carrier": "fuel"})

    if unit == "MWh_fuel":
        efficiencies = n.links.set_index("carrier").efficiency
        efficiency = efficiencies.loc[fuels + " to " + fuels.map(synfuels)].set_axis(
            fuels
        )
        supply = supply.mul(efficiency, level="fuel")

    return supply


def compute_benchmark(
    n: pypsa.Network,
    table: str,
    options: dict,
    eu27: list[str],
    planning_horizons: int,
    load_shedding: dict[str, int],
    low_voltage: bool,
    synfuels: dict[str, str],
    eu27_to_model_scope: Literal[False] | dict[str, dict[int, float]],
) -> pd.DataFrame:
    """
    Compute benchmark metrics from optimized network.

    Parameters
    ----------
    n : pypsa.Network
        Optimised network.
    table : str
        Benchmark metric to compute.
    options : dict
        Full benchmarking configuration.
    eu27 : list[str]
        List of member state of European Union (EU27).
    planning_horizons : int
        The current planning horizon year.
    load_shedding : dict[str, int]
        Value of lost load per carrier.
    low_voltage: bool
        If True, include low voltage buses in the electricity bus carrier list.
    synfuels : dict[str, str]
        Fossil carrier substituted by each TYNDP synthetic fuel.
    eu27_to_model_scope : Literal[False] | dict[str, dict[int, float]]
        Ratio of model scope to EU27 values per key (`solid biomass`, `biogas`) and planning horizon, or False for no scaling.

    Returns
    -------
    pd.DataFrame
        Benchmark data in long format.
    """
    opt = options["tables"][table]
    mapping = opt.get("mapping", {})
    elec_bus_carrier = ["AC", "AC_SRES"] + (["low voltage"] if low_voltage else [])
    supply_comps = ["Generator", "Link"]
    demand_comps = ["Link", "Load"]
    eu27_idx = n.buses[n.buses.country.isin(eu27)].index
    year_share = n.snapshot_weightings.generators.sum() / 8760

    if table == "final_energy_demand":
        grouper = ["bus_carrier"]
        df_countries = (
            n.statistics.withdrawal(
                comps="Load",
                groupby=["bus"] + grouper,
                aggregate_across_components=True,
            )
            .reindex(eu27_idx, level="bus")
            .groupby(level="bus_carrier")
            .sum()
        )

        # Add EU level demands
        df_eu = n.statistics.withdrawal(
            comps="Load",
            groupby=grouper,
            aggregate_across_components=True,
        ).loc[lambda s: ~s.index.isin(df_countries.index)]

        # Biogas not upgraded to biomethane and biomass for heat production are part of the FED in Open-TYNDP
        biomass_opt = options["tables"]["biomass_supply"]
        if eu27_to_model_scope:
            df_eu.loc["solid biomass"] /= eu27_to_model_scope["solid biomass"][
                planning_horizons
            ]
        df_eu.loc["solid biomass"] -= (
            biomass_opt["biogas_not_upgraded"][planning_horizons]
            + biomass_opt["biomass_heat_production"][planning_horizons]
        ) * (1e6 * year_share)

        df = pd.concat([df_countries, df_eu])
        df = df[~df.index.isin(HYBRID_HEAT_CARRIERS)]
    elif table in ["electricity_demand", "electricity_prosumer_demand"]:
        grouper = ["carrier"]
        carriers = ["electricity prosumer", "electricity prosumer btm"]
        if table == "electricity_demand":
            carriers = ["electricity"] + carriers + HYBRID_HEAT_PUMPS
        df = (
            n.statistics.energy_balance(
                comps=demand_comps,
                bus_carrier=elec_bus_carrier,
                groupby=["bus"] + grouper,
                aggregate_across_components=True,
            )
            .mul(-1)
            .reset_index()
            .loc[lambda df: df.carrier.isin(carriers)]
            .assign(bus=lambda df: df.bus.map(n.buses.location))
            .set_index(["bus", "carrier"])
        )
    elif table == "ev_charging":
        grouper = ["carrier"]
        charge = n.statistics.withdrawal(
            comps="Link",
            carrier="BEV charger",
            bus_carrier=elec_bus_carrier,
            groupby=["bus"] + grouper,
            aggregate_across_components=True,
        )
        discharge = n.statistics.supply(
            comps="Link",
            carrier="V2G",
            bus_carrier=elec_bus_carrier,
            groupby=["bus"] + grouper,
            aggregate_across_components=True,
        )
        df = (
            pd.concat([charge, discharge])
            .rename(index=n.buses.location.to_dict(), level="bus")
            .groupby(["bus"] + grouper)
            .sum()
        )
    elif table == "methane_demand":
        grouper = ["carrier"]
        df_countries = (
            n.statistics.withdrawal(
                comps="Link",
                bus_carrier="gas",
                groupby=["bus1"] + grouper,
                aggregate_across_components=True,
            )
            .reindex(eu27_idx, level="bus1")
            .groupby(by=grouper)
            .sum()
        )

        df_eu = (
            n.statistics.withdrawal(
                comps="Link",
                bus_carrier="gas",
                groupby=["bus1"] + grouper,
                aggregate_across_components=True,
            )
            .loc[
                lambda s: (
                    (~s.index.get_level_values("carrier").isin(df_countries.index))
                    & (s.index.get_level_values("bus1").str.startswith("EU"))
                )
            ]
            .groupby(by=grouper)
            .sum()
        )

        df = pd.concat([df_countries, df_eu])
    elif table == "hydrogen_demand":
        grouper = ["carrier"]
        exclusions = [
            "H2 pipeline",
            "H2 cavern-storage charger",
            "H2 tank-storage charger",
        ]
        df = n.statistics.withdrawal(
            comps=demand_comps,
            bus_carrier="H2",
            groupby=["bus"] + grouper,
            aggregate_across_components=True,
        ).loc[lambda df: ~df.index.get_level_values("carrier").isin(exclusions)]
    elif table == "power_capacity":
        grouper = ["carrier"]
        exclusions = [
            "electricity distribution grid",
            "DC",
            "load",
            "SRES grid connection",
            "BEV charger",
            "V2G",
        ] + HYBRID_HEAT_PUMPS
        pumps = ["hydro-phs-pump", "hydro-phs-pure-pump"]
        df = (
            n.statistics.optimal_capacity(
                bus_carrier=elec_bus_carrier,
                groupby=["bus"] + grouper,
                aggregate_across_components=True,
            )
            .loc[lambda x: (x >= 0) | x.index.get_level_values("carrier").isin(pumps)]
            .pipe(assign_bus_carrier, n=n, bus_carrier="AC_SRES")
            .abs()
            .reset_index()
            .loc[lambda df: ~df.carrier.isin(exclusions)]
            .assign(bus=lambda df: df.bus.map(n.buses.location))
            .groupby(["bus"] + grouper)
            .sum()
            .iloc[:, 0]
        )
    elif table == "power_generation":
        grouper = ["carrier"]
        exclusions = [
            "DC",
            "AC_SRES",
            "electricity distribution grid",
            "battery discharger",
            "battery charger",
            "home battery discharger",
            "home battery charger",
            "PHS",
            "hydro-phs-pump",
            "hydro-phs-pure-pump",
            "H2 Electrolysis",
            "V2G",
        ]
        df = (
            n.statistics.supply(
                comps=supply_comps + ["StorageUnit"],
                bus_carrier=elec_bus_carrier,
                groupby=["bus"] + grouper,
                aggregate_across_components=True,
            )
            .pipe(assign_bus_carrier, n=n, bus_carrier="AC_SRES")
            .loc[lambda df: ~df.index.get_level_values("carrier").isin(exclusions)]
        )

        df = (
            df.rename(index=n.buses.location.to_dict(), level=0)
            .groupby(["bus"] + grouper)
            .sum()
        )

        # add curtailment to power generation statistics
        curtailment_exclusions = [
            "other-res-mix",
            "hydro-reservoir",
            "hydro-pondage",
            "hydro-ror",
            "load",
            "dsr",
        ]
        df_curtailment = (
            n.statistics.curtailment(
                bus_carrier=elec_bus_carrier,
                groupby=["bus"] + grouper,
                aggregate_across_components=True,
                components="Generator",
            )
            .loc[
                lambda df: (
                    ~df.index.get_level_values("carrier").isin(curtailment_exclusions)
                )
            ]
            .rename(index=n.buses.location.to_dict(), level="bus")
            .rename(index=lambda _: "dumped energy", level="carrier")
            .groupby(["bus"] + grouper)
            .sum()
        )
        df = pd.concat([df, df_curtailment])
    elif table == "hybrid_heating":
        grouper = ["carrier"]
        df = (
            n.statistics.supply(
                comps="Link",
                bus_carrier=HYBRID_HEAT_CARRIERS,
                groupby=["bus"] + grouper,
                aggregate_across_components=True,
            )
            .rename(index=n.buses.location.to_dict(), level="bus")
            .groupby(["bus"] + grouper)
            .sum()
        )
    elif table in [
        "electricity_demand_shedding_hours",
        "hydrogen_demand_shedding_hours",
    ]:
        carrier = "AC" if "electricity" in table else "H2"
        grouper = ["carrier"]
        df = n.statistics.supply(
            comps=supply_comps,
            bus_carrier=carrier,
            carrier="load",
            groupby=["bus"] + grouper,
            aggregate_across_components=True,
            groupby_time=False,
        )
        df = (
            (df > 1).mul(n.snapshot_weightings.generators, axis=1).sum(axis=1)
        )  # 1 MWh clipping
    elif table == "methane_supply":
        grouper = ["carrier"]
        df_countries = (
            n.statistics.supply(
                comps="Link",
                bus_carrier="gas",
                groupby=["bus0"] + grouper,
                aggregate_across_components=True,
            )
            .reindex(eu27_idx, level="bus0")
            .groupby(by=grouper)
            .sum()
        )

        df_eu = n.statistics.supply(
            comps=supply_comps,
            bus_carrier="gas",
            groupby=grouper,
            aggregate_across_components=True,
        ).loc[lambda s: ~s.index.get_level_values("carrier").isin(df_countries.index)]

        # Synthetic methane by origin in fuel energy instead of its conversion to gas
        synthetic_methane = [
            fuel for fuel, fossil in synfuels.items() if fossil == "gas"
        ]
        df_synfuels = (
            get_synfuel_supply(n, synfuels, unit="MWh_fuel")
            .loc[lambda s: s.index.get_level_values("fuel").isin(synthetic_methane)]
            .droplevel("fuel")
        )
        df_eu = df_eu.drop(
            [f"{fuel} to gas" for fuel in synthetic_methane], errors="ignore"
        )

        df = pd.concat([df_countries, df_eu, df_synfuels])
    elif table == "hydrogen_supply":
        grouper = ["carrier"]
        exclusions = [
            "H2 pipeline",
            "H2 cavern-storage discharger",
            "H2 tank-storage discharger",
        ]
        import_buses = n.buses.index[n.buses.category.eq("import")]
        df = n.statistics.supply(
            comps=supply_comps,
            bus_carrier="H2",
            groupby=["bus"] + grouper,
            aggregate_across_components=True,
        )
        carriers = df.index.get_level_values("carrier")
        df = df[
            ~carriers.isin(exclusions)
            & ~carriers.str.startswith("H2 import")
            & ~df.index.get_level_values("bus").isin(import_buses)
        ]
        df = pd.concat([df, get_h2_imports(n)])
    elif table == "biomass_supply":
        grouper = ["carrier"]
        df_countries = (
            n.statistics.withdrawal(
                comps="Link",
                bus_carrier="solid biomass",
                groupby=["bus1"] + grouper,
                aggregate_across_components=True,
            )
            .reindex(eu27_idx, level="bus1")
            .groupby(by=grouper)
            .sum()
        )
        df_eu = n.statistics.withdrawal(
            comps=demand_comps,
            bus_carrier="solid biomass",
            groupby=grouper,
            aggregate_across_components=True,
        ).loc[lambda s: ~s.index.isin(df_countries.index)]
        if eu27_to_model_scope:
            df_eu /= eu27_to_model_scope["solid biomass"][planning_horizons]
        df_solid_biomass = pd.concat([df_countries, df_eu])

        # Biogas not upgraded to biomethane and biomass for heat production are part of the FED in Open-TYNDP
        biogas_not_upgraded = (
            opt["biogas_not_upgraded"][planning_horizons] * 1e6 * year_share
        )
        heat_production = (
            opt["biomass_heat_production"][planning_horizons] * 1e6 * year_share
        )
        df_solid_biomass.loc["biomass final energy demand"] -= (
            biogas_not_upgraded + heat_production
        )
        df_solid_biomass.loc["for biomethane"] = biogas_not_upgraded
        df_solid_biomass.loc["for heat production"] = heat_production

        eff = float(opt["biomass_to_methane_efficiency"][planning_horizons])

        df_biogas = n.statistics.energy_balance(
            comps="Generator",
            bus_carrier="biogas",
            groupby=grouper,
            aggregate_across_components=True,
        ).div(eff)
        if eu27_to_model_scope:
            df_biogas /= eu27_to_model_scope["biogas"][planning_horizons]

        df = pd.concat([df_solid_biomass, df_biogas])
    elif table == "energy_imports":
        # TODO Account for domestic production of gas and liquid fossil fuels
        # TODO No biomass import is assumed
        grouper = ["carrier"]

        # Hydrogen and synthetic fuel imports
        df_h2 = (
            get_h2_imports(n).reindex(eu27_idx, level="bus").groupby(by=grouper).sum()
        )
        df_synfuels = (
            get_synfuel_supply(n, synfuels, unit="MWh_fuel")
            .droplevel("fuel")
            .loc[lambda s: s.index.isin([f"{fuel} import" for fuel in synfuels])]
        )
        df_imports = pd.concat([df_h2, df_synfuels])

        # Add EU level demands
        df_eu = n.statistics.supply(
            comps="Generator",
            bus_carrier=["oil primary", "gas"],
            groupby=grouper,
            aggregate_across_components=True,
        ).loc[lambda s: ~s.index.isin(df_imports.index)]

        df = pd.concat([df_imports, df_eu])
    elif table == "synfuel_supply":
        # The report is converted to H2 equivalent with the configured efficiencies
        eff_n = n.links.set_index("carrier").efficiency
        for fuel, eff_config in opt.get("synfuel_efficiency", {}).items():
            conversion = f"{fuel} to {synfuels[fuel]}"
            if conversion not in eff_n.index:
                continue
            if not np.isclose(eff_n[conversion], eff_config[planning_horizons]):
                raise ValueError(
                    f"Configured efficiency {eff_config[planning_horizons]} of '{conversion}' "
                    f"does not match the model efficiency {eff_n[conversion]}."
                )
        df = get_synfuel_supply(n, synfuels, unit="MWh_H2").droplevel("fuel")
    elif table in ["electricity_price", "hydrogen_price"]:
        carrier = "AC" if "electricity" in table else "H2"

        # Collect nodes with energy balance; nodes without balance will have the load shedding price
        idx_w_balance = n.statistics.energy_balance(
            bus_carrier=carrier, groupby="bus", aggregate_across_components=True
        ).index

        df = (
            n.statistics.prices(
                bus_carrier=carrier,
                weighting="time",
            )
            .to_frame("value")
            .rename_axis("bus")
            .assign(carrier=carrier)
            .set_index("carrier", append=True)
        )

        mask = ~df.index.get_level_values("bus").isin(idx_w_balance)
        df.loc[mask, :] = np.nan
    elif table in ["electricity_price_excl_shed", "hydrogen_price_excl_shed"]:
        carrier = "AC" if "electricity" in table else "H2"

        voll = load_shedding.get(carrier, np.inf)
        if opt.get("exclude_coupling_effects", False):
            other_carrier = "AC" if "electricity" not in table else "H2"
            coupling_carriers = (
                ["h2-ccgt", "h2-ocgt"] if carrier == "H2" else ["H2 Electrolysis"]
            )
            voll = min(
                voll,
                load_shedding.get(other_carrier, np.inf)
                * n.links.loc[
                    n.links.carrier.isin(coupling_carriers)
                ].efficiency.mean(),
            )

        df = (
            n.statistics.prices(
                bus_carrier=carrier,
                weighting="time",
                groupby_time=False,
            )
            .pipe(lambda x: x.where(x < voll * 0.98))  # Add 2% of numerical tolerance
            .mean(axis=1)
            .to_frame("value")
            .rename_axis("bus")
            .assign(carrier=carrier)
            .set_index("carrier", append=True)
        )
    elif table in ["crossborder_electricity", "crossborder_hydrogen"]:
        carrier = "AC" if "elec" in table else "H2"

        df = (
            n.statistics.transmission(
                bus_carrier=carrier,
                at_port=0,
                aggregate_across_components=True,
                groupby=["bus0", "bus1"],
            )
            .reset_index(name="value")
            .pipe(normalize_direction, cols=["value"])
            .assign(carrier=carrier)
            .groupby(["border", "carrier"])
            .value.sum()
        )
    else:
        logger.warning(f"Unknown benchmark table: {table}")
        df = pd.DataFrame(columns=["carrier"])

    df = (
        df.reset_index()
        .rename(
            columns={
                "bus_carrier": "carrier",
                0: "value",
                "objective": "value",
            }
        )
        .assign(carrier=lambda x: x["carrier"].map(mapping).fillna(x["carrier"]))
    )

    # Add EU27 (load-weighted average for prices)
    if "bus" in [c for c in ["bus", "carrier", "snapshot"] if c in df.columns]:
        if "price" in table:
            excluded = n.buses.index[n.buses.category.isin(["offshore", "import"])]
            df = df.loc[~df.bus.isin(excluded)]
            df_eu = df
            bus_name = "Pan-EU"
            weights = (
                n.statistics.withdrawal(
                    groupby="bus",
                    bus_carrier=carrier,
                )
                .groupby("bus")
                .sum()
                .reindex(df.bus.unique(), fill_value=0)
            )
            normalizer = weights.sum()
        else:
            df_eu = df.loc[lambda x: x["bus"].isin(eu27_idx)]
            bus_name = "EU27"
            weights = pd.Series(1.0, index=df_eu.bus.unique())
            normalizer = 1.0

        df_eu = (
            df_eu.assign(value=lambda x: x.bus.map(weights) * x.value)
            .groupby(by=[c for c in ["carrier", "snapshot"] if c in df.columns])
            .value.sum()
            .div(normalizer)
            .reset_index()
            .assign(bus=bus_name)
        )
        df = pd.concat([df, df_eu])
    elif "border" not in df.columns:
        df = df.assign(bus="EU27")

    op = "sum" if "price" not in table else "mean"
    df = (
        df.groupby(
            by=[c for c in ["bus", "carrier", "snapshot", "border"] if c in df.columns]
        )
        .agg(op)
        .reset_index()
        .assign(
            table=table,
            unit=lambda x: (
                "MWh"
                if opt["unit"] in ENERGY_UNITS
                else "MW"
                if opt["unit"] in POWER_UNITS
                else "EUR/MWh"
                if opt["unit"] in PRICE_UNITS
                else opt["unit"]
            ),
        )
    )

    if "price" in table:
        df = pd.concat(
            [df, price_load_table(weights, table, carrier=df.carrier.unique().item())],
            ignore_index=True,
        )

    return df


if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake(
            "build_statistics",
            horizon="2030",
        )

    configure_logging(snakemake)
    set_scenario_config(snakemake)

    # Parameters
    options = snakemake.params["benchmarking"]
    load_shedding = snakemake.params["load_shedding"]
    low_voltage = snakemake.params["low_voltage"]
    group_tyndp_conventionals = snakemake.params["group_tyndp_conventionals"]
    synfuels = snakemake.params["synfuels"]
    eu27_to_model_scope = snakemake.params["eu27_to_model_scope"]
    cc = coco.CountryConverter()
    eu27 = cc.EU27as("ISO2").ISO2.tolist()
    planning_horizons = int(snakemake.wildcards.horizon)

    # Map Open-TYNDP carrier names to benchmarking carrier names
    add_benchmarking_mappings(
        carrier_mapping_fn=snakemake.input.carrier_mapping,
        tables=options["tables"],
        group_tyndp_conventionals=group_tyndp_conventionals,
    )

    # Read network
    logger.info("Reading network")
    n = pypsa.Network(snakemake.input.network)

    # Optionally remove the last day of the year to have exactly 52 weeks
    if options["remove_last_day"]:
        logger.info("Adjusting snapshot weightings to remove the last day")
        sws = remove_last_day(n.snapshot_weightings.generators)
        n.snapshot_weightings.loc[:, "generators"] = sws
        n.snapshot_weightings.loc[:, "objective"] = sws
        n.snapshot_weightings.loc[:, "stores"] = sws

    compute_model_eu27_prices(n, eu27).to_csv(snakemake.output.prices)

    logger.info("Building benchmark from network")

    tqdm_kwargs = {
        "ascii": False,
        "unit": " benchmark",
        "total": len(options["tables"]),
        "desc": "Computing benchmark",
    }
    benchmarks = []
    for table in tqdm((options["tables"]), **tqdm_kwargs):
        df = compute_benchmark(
            n,
            table=table,
            options=options,
            eu27=eu27,
            planning_horizons=planning_horizons,
            load_shedding=load_shedding,
            low_voltage=low_voltage,
            synfuels=synfuels,
            eu27_to_model_scope=eu27_to_model_scope,
        )
        benchmarks.append(df)

    # Combine all benchmark data
    benchmarks_combined = pd.concat(benchmarks, ignore_index=True).assign(
        year=planning_horizons,
        scenario="TYNDP " + snakemake.params["scenario"],
        source=MODEL_SOURCE,
    )
    if benchmarks_combined.empty:
        logger.warning("No benchmark data was successfully processed")

    # Save data
    benchmarks_combined.to_csv(snakemake.output.benchmarks, index=False)
