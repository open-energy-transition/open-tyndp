# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT
"""
Adds all sector-coupling components to the network, including demand and supply
technologies for the buildings, transport and industry sectors.

.. note::

    This script's functionality has been integrated into :mod:`compose_network`
    in the streamlined workflow. This script is maintained for backwards compatibility.
"""

import logging
from itertools import product
from types import SimpleNamespace

import geopandas as gpd
import networkx as nx
import numpy as np
import pandas as pd
import pypsa
import xarray as xr
from networkx.algorithms import complement
from networkx.algorithms.connectivity.edge_augmentation import k_edge_augmentation
from pypsa.geo import haversine_pts

from scripts._helpers import get, get_temporal_resolution
from scripts.add_electricity import (
    attach_load,
    attach_storageunits,
    attach_stores,
    attach_wind_and_solar,
    calculate_annuity,
    flatten,
)
from scripts.build_co2_totals import build_co2_totals, build_eea_co2, build_eurostat_co2
from scripts.build_transport_demand import transport_degree_factor
from scripts.build_tyndp_electricity_ntc import apply_tyndp_electricity_ntc
from scripts.definitions.heat_sector import HeatSector
from scripts.definitions.heat_system import HeatSystem
from scripts.sb._helpers import (
    _add_new_profiles_to_existing,
    format_band_number,
    get_tyndp_conventional_thermals,
    make_index,
    remove_disconnected_storage_buses,
    remove_zero_capacity_non_extendable,
)

spatial = SimpleNamespace()
logger = logging.getLogger(__name__)

HYDRO_STORE_TECHS = ["hydro-pondage", "hydro-reservoir", "hydro-phs", "hydro-phs-pure"]


def define_spatial(nodes, options, buses_h2_file=None):
    """
    Namespace for spatial.

    Parameters
    ----------
    nodes : list-like
        Nodes to define spatial data for.
    options : dict
        Configuration options containing at least:
        - biomass_spatial : bool
        - co2_spatial : bool
        - gas_network : bool
        - ammonia : bool
        - h2_topology_tyndp : bool
        - methanol : dict
        - regional_oil_demand : bool
        - regional_coal_demand : bool
    buses_h2_file : str, optional
        Path to the file containing TYNDP H2 buses information. Default is None.
    """

    spatial.nodes = nodes

    # biomass

    spatial.biomass = SimpleNamespace()
    spatial.msw = SimpleNamespace()

    if options.get("biomass_spatial", options["biomass_transport"]):
        spatial.biomass.nodes = nodes + " solid biomass"
        spatial.biomass.nodes_unsustainable = nodes + " unsustainable solid biomass"
        spatial.biomass.bioliquids = nodes + " unsustainable bioliquids"
        spatial.biomass.locations = nodes
        spatial.msw.nodes = nodes + " municipal solid waste"
        spatial.msw.locations = nodes
    else:
        spatial.biomass.nodes = ["EU solid biomass"]
        spatial.biomass.nodes_unsustainable = ["EU unsustainable solid biomass"]
        spatial.biomass.bioliquids = ["EU unsustainable bioliquids"]
        spatial.biomass.locations = ["EU"]
        spatial.msw.nodes = ["EU municipal solid waste"]
        spatial.msw.locations = ["EU"]
    spatial.biomass.industry = nodes + " solid biomass for industry"
    spatial.biomass.industry_cc = nodes + " solid biomass for industry CC"
    spatial.biomass.industry.locations = nodes

    spatial.biomass.df = pd.DataFrame(vars(spatial.biomass), index=nodes)
    spatial.msw.df = pd.DataFrame(vars(spatial.msw), index=nodes)

    # co2

    spatial.co2 = SimpleNamespace()

    if options["co2_spatial"]:
        spatial.co2.nodes = nodes + " co2 stored"
        spatial.co2.locations = nodes
        spatial.co2.vents = nodes + " co2 vent"
        spatial.co2.process_emissions = nodes + " process emissions"
        spatial.co2.dense = nodes + " co2 dense"
    else:
        spatial.co2.nodes = ["co2 stored"]
        spatial.co2.locations = ["EU"]
        spatial.co2.vents = ["co2 vent"]
        spatial.co2.process_emissions = ["process emissions"]
        spatial.co2.dense = ["co2 dense"]

    spatial.co2.df = pd.DataFrame(vars(spatial.co2), index=nodes)

    # gas

    spatial.gas = SimpleNamespace()

    if options["gas_network"]:
        spatial.gas.nodes = nodes + " gas"
        spatial.gas.locations = nodes
        spatial.gas.biogas = nodes + " biogas"
        spatial.gas.biogas_to_gas = nodes + " biogas to gas"
        spatial.gas.biogas_to_gas_cc = nodes + " biogas to gas CC"
        if options.get("gas_demand_exogenously"):
            # TODO Improve modelling of the spatially resolved option
            spatial.gas.exo_demand = nodes + " exogenous gas demand"
    else:
        spatial.gas.nodes = ["EU gas"]
        spatial.gas.locations = ["EU"]
        spatial.gas.biogas = ["EU biogas"]
        spatial.gas.biogas_to_gas = ["EU biogas to gas"]
        if options.get("biomass_spatial", options["biomass_transport"]):
            spatial.gas.biogas_to_gas_cc = nodes + " biogas to gas CC"
        else:
            spatial.gas.biogas_to_gas_cc = ["EU biogas to gas CC"]
        if options.get("gas_demand_exogenously"):
            spatial.gas.exo_demand = ["EU exogenous gas demand"]
    spatial.gas.industry = nodes + " gas for industry"
    spatial.gas.industry_cc = nodes + " gas for industry CC"
    spatial.gas.industry.locations = nodes

    spatial.gas.df = pd.DataFrame(vars(spatial.gas), index=nodes)

    # ammonia

    if options["ammonia"]:
        spatial.ammonia = SimpleNamespace()
        if options["ammonia"] == "regional":
            spatial.ammonia.nodes = nodes + " NH3"
            spatial.ammonia.locations = nodes
        else:
            spatial.ammonia.nodes = ["EU NH3"]
            spatial.ammonia.locations = ["EU"]

        spatial.ammonia.df = pd.DataFrame(vars(spatial.ammonia), index=nodes)

    # hydrogen
    spatial.h2 = SimpleNamespace()
    spatial.h2.nodes = nodes + " H2"
    spatial.h2.locations = nodes

    # hydrogen tyndp
    if options["h2_topology_tyndp"] and buses_h2_file:
        spatial.h2_tyndp = SimpleNamespace()
        buses_h2 = gpd.read_file(buses_h2_file).set_index("bus_id")

        spatial.h2_tyndp.nodes = buses_h2.index
        spatial.h2_tyndp.locations = buses_h2.index
        spatial.h2_tyndp.country = buses_h2.country
        spatial.h2_tyndp.x = buses_h2.x
        spatial.h2_tyndp.y = buses_h2.y
        spatial.h2_tyndp.category = buses_h2.category
        spatial.h2_tyndp.df = pd.DataFrame(vars(spatial.h2_tyndp), index=buses_h2.index)
        spatial.buses_h2_z1 = spatial.h2_tyndp.nodes[buses_h2.category == "Z1"]
        spatial.buses_h2_z2 = spatial.h2_tyndp.nodes[buses_h2.category == "Z2"]

    # methanol

    # beware: unlike other carriers, uses locations rather than locations+carriername
    # this allows to avoid separation between nodes and locations

    spatial.methanol = SimpleNamespace()

    spatial.methanol.nodes = ["EU methanol"]
    spatial.methanol.locations = ["EU"]

    methanol = options["methanol"]
    if methanol and methanol["regional_methanol_demand"]:
        spatial.methanol.demand_locations = nodes
        spatial.methanol.industry = nodes + " industry methanol"
        spatial.methanol.shipping = nodes + " shipping methanol"
    else:
        spatial.methanol.demand_locations = ["EU"]
        spatial.methanol.shipping = ["EU shipping methanol"]
        spatial.methanol.industry = ["EU industry methanol"]

    # oil
    spatial.oil = SimpleNamespace()

    spatial.oil.nodes = ["EU oil"]
    spatial.oil.locations = ["EU"]

    if options["regional_oil_demand"]:
        spatial.oil.demand_locations = nodes
        spatial.oil.naphtha = nodes + " naphtha for industry"
        spatial.oil.non_sequestered_hvc = nodes + " non-sequestered HVC"
        spatial.oil.kerosene = nodes + " kerosene for aviation"
        spatial.oil.shipping = nodes + " shipping oil"
        spatial.oil.agriculture_machinery = nodes + " agriculture machinery oil"
        spatial.oil.land_transport = nodes + " land transport oil"
    else:
        spatial.oil.demand_locations = ["EU"]
        spatial.oil.naphtha = ["EU naphtha for industry"]
        spatial.oil.non_sequestered_hvc = ["EU non-sequestered HVC"]
        spatial.oil.kerosene = ["EU kerosene for aviation"]
        spatial.oil.shipping = ["EU shipping oil"]
        spatial.oil.agriculture_machinery = ["EU agriculture machinery oil"]
        spatial.oil.land_transport = ["EU land transport oil"]

    # uranium
    spatial.uranium = SimpleNamespace()
    spatial.uranium.nodes = ["EU uranium"]
    spatial.uranium.locations = ["EU"]

    # coal
    spatial.coal = SimpleNamespace()
    spatial.coal.nodes = ["EU coal"]
    spatial.coal.locations = ["EU"]

    if options["regional_coal_demand"]:
        spatial.coal.demand_locations = nodes
        spatial.coal.industry = nodes + " coal for industry"
    else:
        spatial.coal.demand_locations = ["EU"]
        spatial.coal.industry = ["EU coal for industry"]

    # lignite
    spatial.lignite = SimpleNamespace()
    spatial.lignite.nodes = ["EU lignite"]
    spatial.lignite.locations = ["EU"]

    # deep geothermal
    spatial.geothermal_heat = SimpleNamespace()
    spatial.geothermal_heat.nodes = ["EU enhanced geothermal systems"]
    spatial.geothermal_heat.locations = ["EU"]

    return spatial


def determine_emission_sectors(options):
    sectors = ["electricity"]
    if options["transport"]:
        sectors += ["rail non-elec", "road non-elec"]
    if options["heating"]:
        sectors += ["residential non-elec", "services non-elec"]
    if options["industry"]:
        sectors += [
            "industrial non-elec",
            "industrial processes",
            "domestic aviation",
            "international aviation",
            "domestic navigation",
            "international navigation",
        ]
    if options["agriculture"]:
        sectors += ["agriculture"]

    return sectors


def co2_emissions_year(
    countries, input_eurostat, options, emissions_scope, input_co2, year
):
    """
    Calculate CO2 emissions in one specific year (e.g. 1990 or 2018).
    """
    eea_co2 = build_eea_co2(input_co2, year, emissions_scope)

    eurostat = pd.read_csv(input_eurostat)

    # this only affects the estimation of CO2 emissions for BA, RS, AL, ME, MK, XK
    eurostat_co2 = build_eurostat_co2(eurostat, year)

    co2_totals = build_co2_totals(countries, eea_co2, eurostat_co2)

    sectors = determine_emission_sectors(options)

    co2_emissions = co2_totals.loc[countries, sectors].sum().sum()

    # convert MtCO2 to GtCO2
    co2_emissions *= 0.001

    return co2_emissions


def haversine(p, n):
    coord0 = n.buses.loc[p.bus0, ["x", "y"]].values
    coord1 = n.buses.loc[p.bus1, ["x", "y"]].values
    return 1.5 * haversine_pts(coord0, coord1)


def create_network_topology(
    n, prefix, carriers=["DC"], connector=" -> ", bidirectional=True
):
    """
    Create a network topology from transmission lines and link carrier
    selection.

    Parameters
    ----------
    n : pypsa.Network
    prefix : str
    carriers : list-like
    connector : str
    bidirectional : bool, default True
        True: one link for each connection
        False: one link for each connection and direction (back and forth)

    Returns
    -------
    pd.DataFrame with columns bus0, bus1, length, underwater_fraction
    """

    ln_attrs = ["bus0", "bus1", "length"]
    lk_attrs = ["bus0", "bus1", "length", "underwater_fraction"]
    lk_attrs = n.links.columns.intersection(lk_attrs)

    candidates = pd.concat(
        [n.lines[ln_attrs], n.links.loc[n.links.carrier.isin(carriers), lk_attrs]]
    ).fillna(0)

    # base network topology purely on location not carrier
    candidates["bus0"] = candidates.bus0.map(n.buses.location)
    candidates["bus1"] = candidates.bus1.map(n.buses.location)

    positive_order = candidates.bus0 < candidates.bus1
    candidates_p = candidates[positive_order]
    swap_buses = {"bus0": "bus1", "bus1": "bus0"}
    candidates_n = candidates[~positive_order].rename(columns=swap_buses)
    candidates = pd.concat([candidates_p, candidates_n])

    topo = candidates.groupby(["bus0", "bus1"], as_index=False).mean()
    topo.index = topo.apply(make_index, axis=1, prefix=prefix, connector=connector)

    if not bidirectional:
        topo_reverse = topo.copy()
        topo_reverse.rename(columns=swap_buses, inplace=True)
        topo_reverse.index = topo_reverse.apply(
            make_index, axis=1, prefix=prefix, connector=connector
        )
        topo = pd.concat([topo, topo_reverse])

    return topo


def create_h2_topology_tyndp(n, fn_h2_network):
    """
    Create a TYNDP H2 network topology from the TYNDP H2 reference grid.

    Parameters
    ----------
    n : pypsa.Network
        Network to create H2 topology for.
    fn_h2_network : str
        Pointing to the input TYNDP H2 reference grid csv file.

    Returns
    -------
    pd.DataFrame with columns bus0, bus1, length, underwater_fraction
    """

    h2_pipes = pd.read_csv(fn_h2_network, index_col=0)

    known_buses = h2_pipes.bus0.isin(n.buses.index) & h2_pipes.bus1.isin(n.buses.index)
    if not known_buses.all():
        missing = pd.concat([h2_pipes.bus0, h2_pipes.bus1])[
            ~pd.concat([h2_pipes.bus0, h2_pipes.bus1]).isin(n.buses.index)
        ].unique()
        logger.warning(
            f"Dropping H2 pipes with unknown bus(es): {', '.join(sorted(missing))}"
        )
        h2_pipes = h2_pipes.loc[known_buses]

    h2_pipes["length"] = h2_pipes.apply(haversine, axis=1, args=(n,))

    return h2_pipes


def add_carrier_buses(
    n: pypsa.Network,
    carrier: str,
    costs: pd.DataFrame,
    spatial: SimpleNamespace,
    options: dict,
    cf_industry: dict | None = None,
    nodes: pd.Index | list | set | None = None,
) -> None:
    """
    Add buses and associated components for a specific carrier to the network.

    Creates a new carrier type in the network and adds corresponding buses, stores,
    and potentially generators depending on the carrier type. Special handling is
    implemented for fossil fuels, particularly oil which may include refining processes.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object
    carrier : str
        Name of the energy carrier (e.g., 'gas', 'oil', 'coal', 'nuclear')
    costs : pd.DataFrame
        DataFrame containing cost assumptions for different technologies and fuels
    spatial : SimpleNamespace
        Namespace containing spatial information for different carriers, including
        nodes and locations
    options : dict
        Configuration dictionary, must contain 'fossil_fuels' boolean
    cf_industry : dict, optional
        Dictionary of industrial conversion factors, must contain 'oil_refining_emissions'
        if carrier is 'oil'
    nodes : pd.Index or list or set, optional
        Nodes where the carrier should be added. If None, nodes are taken from
        spatial data for the carrier

    Returns
    -------
    None
        Modifies the network object in-place by adding new components

    Notes
    -----
    - For gas carriers, energy is tracked in MWh_LHV (Lower Heating Value)
    - For other carriers, energy is tracked in MWh_th (thermal)
    - Special handling is implemented for oil refining emissions
    - Storage costs are technology-specific and based on volumetric capacity
    """
    if nodes is None:
        nodes = vars(spatial)[carrier].nodes
    location = vars(spatial)[carrier].locations

    # skip if carrier already exists
    if carrier in n.carriers.index:
        return

    if not isinstance(nodes, pd.Index):
        nodes = pd.Index(nodes)

    n.add("Carrier", carrier)

    unit = "MWh_LHV" if carrier == "gas" else "MWh_th"

    # Calculate carrier-specific storage costs
    if carrier == "gas":
        capital_cost = costs.at["gas storage", "capital_cost"]
    elif carrier == "oil":
        # based on https://www.engineeringtoolbox.com/fuels-higher-calorific-values-d_169.html
        mwh_per_m3 = 44.9 * 724 * 0.278 * 1e-3  # MJ/kg * kg/m3 * kWh/MJ * MWh/kWh
        capital_cost = (
            costs.at["General liquid hydrocarbon storage (product)", "capital_cost"]
            / mwh_per_m3
        )
    elif carrier == "methanol":
        # based on https://www.engineeringtoolbox.com/fossil-fuels-energy-content-d_1298.html
        mwh_per_m3 = 5.54 * 791 * 1e-3  # kWh/kg * kg/m3 * MWh/kWh
        capital_cost = (
            costs.at["General liquid hydrocarbon storage (product)", "capital_cost"]
            / mwh_per_m3
        )
    else:
        capital_cost = 0.1

    n.add("Bus", nodes, location=location, carrier=carrier, unit=unit)

    n.add(
        "Store",
        nodes + " Store",
        bus=nodes,
        e_nom_extendable=True,
        e_cyclic=True,
        carrier=carrier,
        capital_cost=capital_cost,
    )

    fossils = ["coal", "gas", "oil", "lignite", "uranium"]
    if options["fossil_fuels"] and carrier in fossils:
        suffix = ""

        if carrier == "oil" and cf_industry["oil_refining_emissions"] > 0:
            n.add(
                "Bus",
                nodes + " primary",
                location=location,
                carrier=carrier + " primary",
                unit=unit,
            )

            n.add(
                "Link",
                nodes + " refining",
                bus0=nodes + " primary",
                bus1=nodes,
                bus2="co2 atmosphere",
                location=location,
                carrier=carrier + " refining",
                p_nom=1e6,
                efficiency=1
                - (
                    cf_industry["oil_refining_emissions"]
                    / costs.at[carrier, "CO2 intensity"]
                ),
                efficiency2=cf_industry["oil_refining_emissions"],
            )

            suffix = " primary"

        n.add(
            "Generator",
            nodes + suffix,
            bus=nodes + suffix,
            p_nom_extendable=True,
            carrier=carrier + suffix,
            marginal_cost=costs.at[carrier, "fuel"],
        )


# TODO: PyPSA-Eur merge issue
def remove_elec_base_techs(n: pypsa.Network, carriers_to_keep: dict) -> None:
    """
    Remove conventional generators (e.g. OCGT) and storage units (e.g.
    batteries and H2) from base electricity-only network, since they're added
    here differently using links.

    Parameters
    ----------
    n : pypsa.Network
        Network to remove components from
    carriers_to_keep : dict
        Dictionary specifying which carriers to keep for each component type
        e.g. {'Generator': ['hydro'], 'StorageUnit': ['PHS']}
    """
    for c in n.components[list(carriers_to_keep.keys())]:
        if c.static.empty:
            continue
        to_keep = carriers_to_keep[c.name]
        to_remove = pd.Index(c.static.carrier.unique()).symmetric_difference(to_keep)
        if to_remove.empty:
            continue
        logger.info(f"Removing {c.list_name} with carrier {list(to_remove)}")
        names = c.static.index[c.static.carrier.isin(to_remove)]
        n.remove(c.name, names)
        n.carriers.drop(to_remove, inplace=True, errors="ignore")


# TODO: PyPSA-Eur merge issue
def remove_non_electric_buses(n):
    """
    Remove buses from pypsa-eur with carriers which are not AC buses.
    """
    if to_drop := list(n.buses.query("carrier not in ['AC', 'DC']").carrier.unique()):
        logger.info(f"Drop buses from PyPSA-Eur with carrier: {to_drop}")
        n.buses = n.buses[n.buses.carrier.isin(["AC", "DC"])]


def patch_electricity_network(n, carriers_to_keep):
    remove_elec_base_techs(n, carriers_to_keep)
    remove_non_electric_buses(n)


def add_eu_bus(n, x=-5.5, y=46):
    """
    Add EU bus to the network.

    This cosmetic bus serves as a reference point for the location of
    the EU buses in the plots and summaries.
    """
    n.add("Bus", "EU", location="EU", x=x, y=y, carrier="none")
    n.add("Carrier", "none")


def add_co2_tracking(
    n,
    costs,
    options,
    spatial,
    sequestration_potential_file=None,
    co2_price: float = 0.0,
    co2_liquefaction=False,
):
    """
    Add CO2 tracking components to the network including atmospheric CO2,
    CO2 storage, and sequestration infrastructure.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object
    costs : pd.DataFrame
        Cost assumptions for different technologies, must include
        'CO2 storage tank' with 'capital_cost' column
    options : dict
        Configuration options containing at least:
        - regional_co2_sequestration_potential : dict
            Dict with keys ``enable`` (bool), ``max_size`` (float),
            ``years_of_storage`` (float).
        - co2_sequestration_cost: float
        - co2_sequestration_lifetime: float
        - co2_vent: bool
    spatial : SimpleNamespace
        Configuration options containing at least:
        - co2.df: DataFrame with CO2 network nodes, locations, vents (optional)
    sequestration_potential_file : str, optional
        Path to CSV file containing regional CO2 sequestration potentials.
        Required if ``options["regional_co2_sequestration_potential"]["enable"]`` is True.
    co2_price : float, optional
        CO2 price that needs to be paid for emitting into the atmosphere and which is
        gained by removing from the atmosphere.
    co2_liquefaction : bool, optional
        Whether to consider the liquefaction step with investment costs and electricity demand for compressors.

    Returns
    -------
    None
        Modifies the network object in-place by adding CO2-related components.

    Notes
    -----
    Adds several components to track CO2:
    - Atmospheric CO2 store
    - CO2 storage tanks
    - CO2 sequestration infrastructure
    - Optional CO2 venting facilities
    """
    # minus sign because opposite to how fossil fuels used:
    # CH4 burning puts CH4 down, atmosphere up
    n.add("Carrier", "co2", co2_emissions=-1.0)

    # this tracks CO2 in the atmosphere
    n.add("Bus", "co2 atmosphere", location="EU", carrier="co2", unit="t_co2")

    # can also be negative
    n.add(
        "Store",
        "co2 atmosphere",
        e_nom=np.inf,
        e_min_pu=-1,
        carrier="co2",
        bus="co2 atmosphere",
        marginal_cost=-co2_price,
    )

    # add CO2 tanks
    n.add(
        "Bus",
        spatial.co2.nodes,
        location=spatial.co2.locations,
        carrier="co2 stored",
        unit="t_co2",
    )

    n.add(
        "Store",
        spatial.co2.nodes,
        e_nom_extendable=True,
        capital_cost=costs.at["CO2 storage tank", "capital_cost"],
        carrier="co2 stored",
        e_cyclic=True,
        bus=spatial.co2.nodes,
    )
    n.add("Carrier", "co2 stored")

    # this tracks CO2 sequestered, e.g. underground
    sequestration_buses = pd.Index(spatial.co2.nodes).str.replace(
        " stored", " sequestered"
    )
    n.add(
        "Bus",
        sequestration_buses,
        location=spatial.co2.locations,
        carrier="co2 sequestered",
        unit="t_co2",
    )
    if co2_liquefaction:
        n.add("Carrier", "co2 dense")
        n.add(
            "Bus",
            spatial.co2.dense,
            x=n.buses.loc[spatial.co2.locations, "x"].values,
            y=n.buses.loc[spatial.co2.locations, "y"].values,
            location=spatial.co2.locations,
            carrier="co2 dense",
            unit="t_co2",
        )
        n.add("Carrier", "co2 compression")
        n.add(
            "Link",
            spatial.co2.dense,
            bus0=spatial.co2.nodes,
            bus1=spatial.co2.dense,
            bus2=spatial.nodes,
            capital_cost=costs.at["CO2 dense phase compression", "capital_cost"],
            efficiency=1.0,
            efficiency2=-costs.at["CO2 dense phase compression", "electricity-input"],
            p_nom_extendable=True,
            carrier="co2 compression",
            unit="t_co2",
        )
        n.add("Carrier", "co2 expansion")
        n.add(
            "Link",
            spatial.co2.nodes,
            suffix=" expansion",
            bus0=spatial.co2.dense,
            bus1=spatial.co2.nodes,
            efficiency=1.0,
            p_nom=1e7,
            carrier="co2 expansion",
            unit="t_co2",
        )
        n.add(
            "Link",
            sequestration_buses,
            bus0=spatial.co2.dense,
            bus1=sequestration_buses,
            carrier="co2 sequestered",
            marginal_cost=options["co2_sequestration_cost"],
            efficiency=1.0,
            p_nom=np.inf,
            p_nom_extendable=False,
        )

    else:
        n.add(
            "Link",
            sequestration_buses,
            bus0=spatial.co2.nodes,
            bus1=sequestration_buses,
            carrier="co2 sequestered",
            marginal_cost=options["co2_sequestration_cost"],
            efficiency=1.0,
            p_nom=np.inf,
            p_nom_extendable=False,
        )

    if options["regional_co2_sequestration_potential"]["enable"]:
        if sequestration_potential_file is None:
            raise ValueError(
                "sequestration_potential_file must be provided when "
                "regional_co2_sequestration_potential is enabled"
            )
        upper_limit = (
            options["regional_co2_sequestration_potential"]["max_size"] * 1e3
        )  # Mt
        annualiser = options["regional_co2_sequestration_potential"]["years_of_storage"]
        df = pd.read_csv(sequestration_potential_file, index_col=0)
        if df.shape == (1, 1):
            # if only one value, manually convert to a Series
            e_nom_max = pd.Series(df.iloc[0, 0], index=df.index)
        else:
            e_nom_max = df.squeeze()

        e_nom_max = (
            e_nom_max.reindex(spatial.co2.locations)
            .fillna(0.0)
            .clip(upper=upper_limit)
            .mul(1e6)
            / annualiser
        )  # t
        e_nom_max = e_nom_max.rename(index=lambda x: x + " co2 sequestered")
    else:
        e_nom_max = np.inf

    n.add(
        "Store",
        sequestration_buses,
        e_nom_extendable=True,
        e_nom_max=e_nom_max,
        marginal_cost=-0.1,
        bus=sequestration_buses,
        lifetime=options["co2_sequestration_lifetime"],
        carrier="co2 sequestered",
    )

    n.add("Carrier", "co2 sequestered")

    if options["co2_vent"]:
        n.add(
            "Link",
            spatial.co2.vents,
            bus0=spatial.co2.nodes,
            bus1="co2 atmosphere",
            carrier="co2 vent",
            efficiency=1.0,
            p_nom_extendable=True,
        )


def add_co2_network(n, costs, co2_network_cost_factor=1.0, co2_liquefaction=False):
    """
    Add CO2 transport network to the PyPSA network.

    Creates a CO2 pipeline network with both onshore and submarine pipeline segments,
    considering different costs for each type. The network allows bidirectional flow
    and is extendable.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object
    costs : pd.DataFrame
        Cost assumptions for different technologies. Must contain entries for
        'CO2 pipeline' and 'CO2 submarine pipeline' with 'capital_cost' and 'lifetime'
        columns
    co2_network_cost_factor : float, optional
        Factor to scale the capital costs of the CO2 network, default 1.0
    co2_liquefaction : bool, optional
        Whether to consider the liquefaction step for CO2 transport in dense phase or not. If True, compressor investment costs and electricity demand for compression are considered.

    Returns
    -------
    None
        Modifies the network object in-place by adding CO2 pipeline links

    Notes
    -----
    The function creates bidirectional CO2 pipeline links between nodes, with costs
    depending on the underwater fraction of the pipeline. The network topology is
    created using the create_network_topology helper function.
    """
    logger.info("Adding CO2 network.")
    co2_links = create_network_topology(n, "CO2 pipeline ")

    if "underwater_fraction" not in co2_links.columns:
        co2_links["underwater_fraction"] = 0.0

    cost_onshore = (
        (1 - co2_links.underwater_fraction)
        * costs.at["CO2 pipeline", "capital_cost"]
        * co2_links.length
    )
    cost_submarine = (
        co2_links.underwater_fraction
        * costs.at["CO2 submarine pipeline", "capital_cost"]
        * co2_links.length
    )
    capital_cost = cost_onshore + cost_submarine
    capital_cost *= co2_network_cost_factor

    if co2_liquefaction:
        suffix = " co2 dense"
    else:
        suffix = " co2 stored"

    n.add(
        "Link",
        co2_links.index,
        bus0=co2_links.bus0.values + suffix,
        bus1=co2_links.bus1.values + suffix,
        p_min_pu=-1,
        p_nom_extendable=True,
        length=co2_links.length.values,
        capital_cost=capital_cost.values,
        carrier="CO2 pipeline",
        lifetime=costs.at["CO2 pipeline", "lifetime"],
    )


def add_allam_gas(
    n: pypsa.Network,
    costs: pd.DataFrame,
    pop_layout: pd.DataFrame,
    spatial: SimpleNamespace,
) -> None:
    """
    Add Allam cycle gas power plants to the network as Link components.

    Allam cycle plants are modeled as links with four buses:
    - Input: natural gas
    - Output: electricity
    - Output: CO2 for storage/usage (98% of emissions)
    - Output: CO2 to atmosphere (2% of emissions)

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object
    costs : pd.DataFrame
        Costs and parameters for different technologies. Must contain 'allam' and 'gas'
        entries with columns for 'fixed', 'VOM', 'efficiency', 'lifetime', and
        'CO2 intensity' parameters
    pop_layout : pd.DataFrame
        DataFrame containing population layout data with nodes as index
    spatial : SimpleNamespace
        Container for spatial data with attributes:
        - gas.df: DataFrame with gas network nodes
        - co2.df: DataFrame with CO2 network nodes
        Both DataFrames must have a 'nodes' column

    Returns
    -------
    None
        Modifies the network object in-place by adding Allam cycle plants as Links

    Notes
    -----
    The Allam cycle is a novel natural gas power plant design with integrated
    carbon capture. It captures approximately 98% of CO2 emissions, with 2%
    going to the atmosphere.
    """
    logger.info("Adding Allam cycle gas power plants.")

    nodes = pop_layout.index

    n.add(
        "Link",
        nodes,
        suffix=" allam gas",
        bus0=spatial.gas.df.loc[nodes, "nodes"].values,
        bus1=nodes,
        bus2=spatial.co2.df.loc[nodes, "nodes"].values,
        bus3="co2 atmosphere",
        carrier="allam gas",
        p_nom_extendable=True,
        capital_cost=costs.at["allam", "capital_cost"]
        * costs.at["allam", "efficiency"],
        marginal_cost=costs.at["allam", "VOM"] * costs.at["allam", "efficiency"],
        efficiency=costs.at["allam", "efficiency"],
        efficiency2=0.98 * costs.at["gas", "CO2 intensity"],
        efficiency3=0.02 * costs.at["gas", "CO2 intensity"],
        lifetime=costs.at["allam", "lifetime"],
    )


def add_biomass_to_methanol(n, costs, spatial):
    n.add(
        "Link",
        spatial.biomass.nodes,
        suffix=" biomass-to-methanol",
        bus0=spatial.biomass.nodes,
        bus1=spatial.methanol.nodes,
        bus2="co2 atmosphere",
        carrier="biomass-to-methanol",
        lifetime=costs.at["biomass-to-methanol", "lifetime"],
        efficiency=costs.at["biomass-to-methanol", "efficiency"],
        efficiency2=-costs.at["solid biomass", "CO2 intensity"]
        + costs.at["biomass-to-methanol", "CO2 stored"],
        p_nom_extendable=True,
        capital_cost=costs.at["biomass-to-methanol", "capital_cost"]
        * costs.at["biomass-to-methanol", "efficiency"],
        marginal_cost=costs.loc["biomass-to-methanol", "VOM"]
        * costs.at["biomass-to-methanol", "efficiency"],
    )


def add_biomass_to_methanol_cc(n, costs, spatial):
    n.add(
        "Link",
        spatial.biomass.nodes,
        suffix=" biomass-to-methanol CC",
        bus0=spatial.biomass.nodes,
        bus1=spatial.methanol.nodes,
        bus2="co2 atmosphere",
        bus3=spatial.co2.nodes,
        carrier="biomass-to-methanol CC",
        lifetime=costs.at["biomass-to-methanol", "lifetime"],
        efficiency=costs.at["biomass-to-methanol", "efficiency"],
        efficiency2=-costs.at["solid biomass", "CO2 intensity"]
        + costs.at["biomass-to-methanol", "CO2 stored"]
        * (1 - costs.at["biomass-to-methanol", "capture rate"]),
        efficiency3=costs.at["biomass-to-methanol", "CO2 stored"]
        * costs.at["biomass-to-methanol", "capture rate"],
        p_nom_extendable=True,
        capital_cost=costs.at["biomass-to-methanol", "capital_cost"]
        * costs.at["biomass-to-methanol", "efficiency"]
        + costs.at["biomass CHP capture", "capital_cost"]
        * costs.at["biomass-to-methanol", "CO2 stored"],
        marginal_cost=costs.loc["biomass-to-methanol", "VOM"]
        * costs.at["biomass-to-methanol", "efficiency"],
    )


def add_methanol_to_power(n, costs, pop_layout, spatial, options, types=None):
    if types is None:
        types = {}

    nodes = pop_layout.index

    if types["allam"]:
        logger.info("Adding Allam cycle methanol power plants.")

        n.add(
            "Link",
            nodes,
            suffix=" allam methanol",
            bus0=spatial.methanol.nodes,
            bus1=nodes,
            bus2=spatial.co2.df.loc[nodes, "nodes"].values,
            bus3="co2 atmosphere",
            carrier="allam methanol",
            p_nom_extendable=True,
            capital_cost=costs.at["allam", "capital_cost"]
            * costs.at["allam", "efficiency"],
            marginal_cost=costs.at["allam", "VOM"] * costs.at["allam", "efficiency"],
            efficiency=costs.at["allam", "efficiency"],
            efficiency2=0.98 * costs.at["methanolisation", "carbondioxide-input"],
            efficiency3=0.02 * costs.at["methanolisation", "carbondioxide-input"],
            lifetime=25,
        )

    if types["ccgt"]:
        logger.info("Adding methanol CCGT power plants.")

        # efficiency * EUR/MW * (annuity + FOM)
        capital_cost = costs.at["CCGT", "efficiency"] * costs.at["CCGT", "capital_cost"]

        n.add(
            "Link",
            nodes,
            suffix=" CCGT methanol",
            bus0=spatial.methanol.nodes,
            bus1=nodes,
            bus2="co2 atmosphere",
            carrier="CCGT methanol",
            p_nom_extendable=True,
            capital_cost=capital_cost,
            marginal_cost=costs.at["CCGT", "VOM"]
            * costs.at["CCGT", "efficiency"],  # NB: VOM is per MWel
            efficiency=costs.at["CCGT", "efficiency"],
            efficiency2=costs.at["methanolisation", "carbondioxide-input"],
            lifetime=costs.at["CCGT", "lifetime"],
        )

    if types["ccgt_cc"]:
        logger.info(
            "Adding methanol CCGT power plants with post-combustion carbon capture."
        )

        # efficiency * EUR/MW * (annuity + FOM)
        capital_cost = costs.at["CCGT", "efficiency"] * costs.at["CCGT", "capital_cost"]

        capital_cost_cc = (
            capital_cost
            + costs.at["cement capture", "capital_cost"]
            * options["cc_capital_cost_factor"]["gas"]
            * costs.at["methanolisation", "carbondioxide-input"]
        )
        efficiency_cc = (
            costs.at["CCGT", "efficiency"]
            - (
                costs.at["cement capture", "electricity-input"]
                + costs.at["cement capture", "compression-electricity-input"]
            )
            * costs.at["methanolisation", "carbondioxide-input"]
        )

        n.add(
            "Link",
            nodes,
            suffix=" CCGT methanol CC",
            bus0=spatial.methanol.nodes,
            bus1=nodes,
            bus2=spatial.co2.df.loc[nodes, "nodes"].values,
            bus3="co2 atmosphere",
            carrier="CCGT methanol CC",
            p_nom_extendable=True,
            capital_cost=capital_cost_cc,
            marginal_cost=costs.at["CCGT", "VOM"]
            * costs.at["CCGT", "efficiency"],  # NB: VOM is per MWel
            efficiency=efficiency_cc,
            efficiency2=costs.at["cement capture", "capture_rate"]
            * costs.at["methanolisation", "carbondioxide-input"],
            efficiency3=(1 - costs.at["cement capture", "capture_rate"])
            * costs.at["methanolisation", "carbondioxide-input"],
            lifetime=costs.at["CCGT", "lifetime"],
        )

    if types["ocgt"]:
        logger.info("Adding methanol OCGT power plants.")

        n.add(
            "Link",
            nodes,
            suffix=" OCGT methanol",
            bus0=spatial.methanol.nodes,
            bus1=nodes,
            bus2="co2 atmosphere",
            carrier="OCGT methanol",
            p_nom_extendable=True,
            capital_cost=costs.at["OCGT", "capital_cost"]
            * costs.at["OCGT", "efficiency"],
            marginal_cost=costs.at["OCGT", "VOM"] * costs.at["OCGT", "efficiency"],
            efficiency=costs.at["OCGT", "efficiency"],
            efficiency2=costs.at["methanolisation", "carbondioxide-input"],
            lifetime=costs.at["OCGT", "lifetime"],
        )


def add_methanol_reforming(n, costs, spatial):
    logger.info("Adding methanol steam reforming.")

    tech = "Methanol steam reforming"

    capital_cost = costs.at[tech, "capital_cost"] / costs.at[tech, "methanol-input"]

    n.add(
        "Link",
        spatial.h2.locations,
        suffix=f" {tech}",
        bus0=spatial.methanol.nodes,
        bus1=spatial.h2.nodes,
        bus2="co2 atmosphere",
        p_nom_extendable=True,
        capital_cost=capital_cost,
        efficiency=1 / costs.at[tech, "methanol-input"],
        efficiency2=costs.at["methanolisation", "carbondioxide-input"],
        carrier=tech,
        lifetime=costs.at[tech, "lifetime"],
    )


def add_methanol_reforming_cc(n, costs, spatial, options):
    logger.info("Adding methanol steam reforming with carbon capture.")

    tech = "Methanol steam reforming"

    # TODO: heat release and electricity demand for process and carbon capture
    # but the energy demands for carbon capture have not yet been added for other CC processes
    # 10.1016/j.rser.2020.110171: 0.129 kWh_e/kWh_H2, -0.09 kWh_heat/kWh_H2

    capital_cost = costs.at[tech, "capital_cost"] / costs.at[tech, "methanol-input"]

    capital_cost_cc = (
        capital_cost
        + costs.at["cement capture", "capital_cost"]
        * options["cc_capital_cost_factor"]["gas"]
        * costs.at["methanolisation", "carbondioxide-input"]
    )
    electricity_cc = (
        costs.at["cement capture", "electricity-input"]
        + costs.at["cement capture", "compression-electricity-input"]
    ) * costs.at["methanolisation", "carbondioxide-input"]

    n.add(
        "Link",
        spatial.h2.locations,
        suffix=f" {tech} CC",
        bus0=spatial.methanol.nodes,
        bus1=spatial.h2.nodes,
        bus2="co2 atmosphere",
        bus3=spatial.co2.nodes,
        bus4=spatial.h2.locations,
        p_nom_extendable=True,
        capital_cost=capital_cost_cc,
        efficiency=1 / costs.at[tech, "methanol-input"],
        efficiency2=(1 - costs.at["cement capture", "capture_rate"])
        * costs.at["methanolisation", "carbondioxide-input"],
        efficiency3=costs.at["cement capture", "capture_rate"]
        * costs.at["methanolisation", "carbondioxide-input"],
        efficiency4=-electricity_cc,
        carrier=f"{tech} CC",
        lifetime=costs.at[tech, "lifetime"],
    )


def add_dac(n, costs, spatial):
    heat_carriers = ["urban central heat", "services urban decentral heat"]
    heat_buses = n.buses.index[n.buses.carrier.isin(heat_carriers)]
    locations = n.buses.location[heat_buses]

    electricity_input = (
        costs.at["direct air capture", "electricity-input"]
        + costs.at["direct air capture", "compression-electricity-input"]
    )  # MWh_el / tCO2
    heat_input = (
        costs.at["direct air capture", "heat-input"]
        - costs.at["direct air capture", "compression-heat-output"]
    )  # MWh_th / tCO2

    n.add(
        "Link",
        heat_buses.str.replace(" heat", " DAC"),
        bus0=locations.values,
        bus1=heat_buses,
        bus2="co2 atmosphere",
        bus3=spatial.co2.df.loc[locations, "nodes"].values,
        carrier="DAC",
        capital_cost=costs.at["direct air capture", "capital_cost"] / electricity_input,
        efficiency=-heat_input / electricity_input,
        efficiency2=-1 / electricity_input,
        efficiency3=1 / electricity_input,
        p_nom_extendable=True,
        lifetime=costs.at["direct air capture", "lifetime"],
    )


def cycling_shift(df, steps=1):
    """
    Cyclic shift on index of pd.Series|pd.DataFrame by number of steps.
    """
    new_index = np.roll(df.index, steps)
    return df.reindex(index=new_index).set_axis(df.index)


def _other_non_res_link_names(df: pd.DataFrame) -> pd.Series:
    """
    Format link names for PEMMDB Other Non-RES price bands.

    The names are formatted as: "{bus}-{index_carrier}-{price}eur", e.g., "DE00-other-non-res-gas-ccgt-old1-70.65eur" or "TR00-other-non-res-oil-shale-old-0eur".
    """

    return (
        df["bus"].astype(str)
        + "-"
        + df["index_carrier"].astype(str)
        + "-"
        + format_band_number(df["price"])
        + "eur"
    )


def _fill_other_non_res_efficiency(
    pemmdb_capacities: pd.DataFrame, costs: pd.DataFrame, group_conventionals: bool
) -> pd.DataFrame:
    """
    Fill missing efficiencies of Other Non-RES price bands with technology assumptions.

    Parameters
    ----------
    pemmdb_capacities : pd.DataFrame
        All PEMMDB capacities.
    costs : pd.DataFrame
        DataFrame containing cost and technical parameters for different technologies.
    group_conventionals : bool
        Whether TYNDP conventional carriers are aggregated into higher level groups.

    Returns
    -------
    pd.DataFrame
        PEMMDB capacities with a positive efficiency for all Other Non-RES price bands.
    """
    id_col = "open_tyndp_type" if group_conventionals else "index_carrier"
    missing = pemmdb_capacities.index_carrier.str.startswith(
        "other-non-res", na=False
    ) & ~(pemmdb_capacities.efficiency > 0)
    if not missing.any():
        return pemmdb_capacities

    techs = pemmdb_capacities.loc[missing, id_col]
    filled = costs.loc[techs.str.removeprefix("other-non-res-"), "efficiency"].values
    logger.warning(
        "PEMMDB gives no efficiency for Other Non-RES price bands, using technology assumptions instead: "
        + ", ".join(
            f"{bus} {tech} {p_nom:.0f} MW (efficiency {eff:.2f})"
            for bus, tech, p_nom, eff in zip(
                techs.index, techs, pemmdb_capacities.loc[missing, "p_nom"], filled
            )
        )
    )
    pemmdb_capacities = pemmdb_capacities.copy()
    pemmdb_capacities.loc[missing, "efficiency"] = filled
    return pemmdb_capacities


def _marginal_cost_factors(adjustments: dict | bool, investment_year: int) -> dict:
    """
    Marginal cost factors by carrier of Generators and Stores in ``adjustments: factor``.
    """
    factors = adjustments["factor"] if adjustments else {}
    return {
        carrier: get(attrs["marginal_cost"], investment_year)
        for c in ["Generator", "Store"]
        for carrier, attrs in (factors or {}).get(c, {}).items()
        if "marginal_cost" in attrs
    }


def _delivered_fuel_cost(
    n: pypsa.Network,
    carrier: str,
    costs: pd.DataFrame,
    cost_factors: dict,
) -> float:
    """
    Cost of one MWh at the fuel carrier bus, including refining losses and refining CO2 costs.

    Fuel and CO2 prices are scaled by ``cost_factors``, the marginal cost factors applied in
    `compose_network` to the fuel Generator (``{carrier} primary`` with refining) and the CO2 Store.
    """
    refining = n.links[n.links.carrier == f"{carrier} refining"]
    if refining.empty:
        return costs.at[carrier, "fuel"] * cost_factors.get(carrier, 1.0)
    fuel_price = costs.at[carrier, "fuel"] * cost_factors.get(f"{carrier} primary", 1.0)
    co2_price = -n.stores.at["co2 atmosphere", "marginal_cost"] * cost_factors.get(
        "co2", 1.0
    )
    efficiency, emissions = refining.iloc[0][["efficiency", "efficiency2"]]
    return (fuel_price + emissions * co2_price) / efficiency


def _add_other_non_res_tyndp(
    n: pypsa.Network,
    generator: str,
    carrier: str,
    carrier_nodes: list[str],
    spatial: SimpleNamespace,
    costs: pd.DataFrame,
    pemmdb_capacities: pd.DataFrame,
    cost_factors: dict,
) -> None:
    """
    Add TYNDP Other Non-RES price bands to the network.

    Creates links between carrier buses and demand nodes for Other Non-RES generators of different price bands,
    including their efficiency, costs, and CO2 emissions. To follow offer prices of the bands, the fuel is virtually
    free and CO2 emissions are priced through the `co2 atmosphere` bus, so the marginal cost per MWh_el is
    the offer price plus the CO2 cost. The subtracted fuel cost includes refining losses and refining CO2 costs
    for oil, while refining emissions stay in the CO2 balance. Gas bands use the fossil gas CO2 factor, except bands with a PEMMDB
    CO2 factor of 0, which stay emission-free. Hydrogen bands draw from a free hydrogen fuel bus outside the hydrogen market,
    since the TYNDP market model dispatches them at their offer price.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    generator : str
        Name of the Other Non-RES generator.
    carrier : str
        Name of the Other Non-RES fuel carrier.
    carrier_nodes : list[str]
        Nodes of the fuel carrier.
    spatial : SimpleNamespace
        Namespace containing spatial information for different carriers,
        including nodes and locations.
    costs : pd.DataFrame
        DataFrame containing cost and technical parameters for different technologies.
    pemmdb_capacities : pd.DataFrame
        Dataframe containing PEMMDB capacities including information on the different Other Non-RES price bands.
    cost_factors : dict
        Marginal cost factors by carrier from ``adjustments``, applied to the subtracted fuel cost.

    Returns
    -------
    None
        Modifies the network object in-place by adding TYNDP Other Non-RES price bands
    """
    query = "" if "ccs" in generator else "not"

    price_bands = pemmdb_capacities.query(
        f"index_carrier.str.startswith(@generator) and {query} index_carrier.str.contains('ccs')",
    ).reset_index()
    names = _other_non_res_link_names(price_bands)
    if names.duplicated().any():
        raise ValueError(
            f"Duplicate Other Non-RES price band names: {names[names.duplicated()].tolist()}"
        )

    nodes = price_bands.bus.values

    offer_price = price_bands.price
    fuel_price = _delivered_fuel_cost(n, carrier, costs, cost_factors)
    marginal_cost = (
        offer_price * price_bands.efficiency - fuel_price
    ).values  # EUR/MWhth

    capture_rate = costs.at[generator, "capture_rate"] if "ccs" in generator else 0.0
    # Convert PEMMDB CO2 factors from t/MWh_el to t/MWh_th using band efficiency
    co2_factor = (price_bands.co2_factor * price_bands.efficiency).values
    if carrier == "gas":
        co2_factor = np.where(
            co2_factor > 0,
            costs.at["gas", "CO2 intensity"] * (1 - capture_rate),
            0.0,
        )

    attrs = dict(
        bus0=carrier_nodes,
        bus1=nodes,
        bus2="co2 atmosphere",
        carrier=generator,
        p_nom_extendable=False,
        marginal_cost=marginal_cost,
        efficiency=price_bands.efficiency.values,
        efficiency2=co2_factor,
        lifetime=costs.at[generator, "lifetime"],
    )

    if "ccs" in generator:
        attrs |= dict(
            bus3=spatial.co2.df.loc[nodes, "nodes"].values,
            efficiency3=capture_rate * co2_factor / (1 - capture_rate),
        )

    n.add("Link", names, **attrs)


def add_thermal_generation_tyndp(
    n: pypsa.Network,
    costs: pd.DataFrame,
    nodes: pd.Index,
    tyndp_conventionals: dict[str, str],
    spatial: SimpleNamespace,
    options: dict,
    cf_industry: dict,
    pemmdb_capacities: pd.DataFrame,
    cost_factors: dict,
) -> None:
    """
    Add TYNDP conventional thermal electricity generation technologies to the network.

    Creates links between carrier buses and demand nodes for conventional generators,
    including their efficiency, costs, and CO2 emissions.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    costs : pd.DataFrame
        DataFrame containing cost and technical parameters for different technologies.
    nodes : pd.Index
        pd.Index with demand nodes.
    tyndp_conventionals : dict[str, str]
        Dictionary mapping TYNDP conventional generation technologies to their energy carriers.
    spatial : SimpleNamespace
        Namespace containing spatial information for different carriers,
        including nodes and locations.
    options : dict
        Configuration dictionary containing settings for the model.
    cf_industry : dict
        Dictionary of industrial conversion factors, needed for carrier buses.
    pemmdb_capacities: pd.DataFrame
        Dataframe containing PEMMDB capacities including Other Non-RES price band information.
    cost_factors : dict
        Marginal cost factors by carrier from ``adjustments``, applied to the fuel cost subtracted from Other Non-RES price bands.

    Returns
    -------
    None
        Modifies the network object in-place by adding TYNDP generation components

    Notes
    -----
    - Currently, default PyPSA-Eur technology assumptions are used, hence costs (VOM and fixed) are given per MWel and automatically adjusted by efficiency
    - CO2 emissions are tracked through a link to the 'co2 atmosphere' bus
    - Generator lifetimes are considered in the capital cost calculation
    """

    for generator, carrier in tyndp_conventionals.items():
        carrier_nodes = vars(spatial)[carrier].nodes

        add_carrier_buses(
            n=n,
            carrier=carrier,
            costs=costs,
            spatial=spatial,
            options=options,
            cf_industry=cf_industry,
        )

        # Add TYNDP Other Non-RES price bands to the network
        if "other-non-res" in generator:
            _add_other_non_res_tyndp(
                n=n,
                generator=generator,
                carrier=carrier,
                carrier_nodes=carrier_nodes,
                spatial=spatial,
                costs=costs,
                pemmdb_capacities=pemmdb_capacities,
                cost_factors=cost_factors,
            )

        # Otherwise, add CCS conventional power plants using TYNDP capture rates and default PyPSA-Eur assumptions for capital cost
        # TODO: Update with TYNDP specific assumptions
        elif "ccs" in generator:
            co2_intensity = costs.at[carrier, "CO2 intensity"]
            capture_rate = costs.at[generator, "capture_rate"]
            n.add(
                "Link",
                nodes + " " + generator,
                bus0=carrier_nodes,
                bus1=nodes,
                bus2="co2 atmosphere",
                bus3=spatial.co2.df.loc[nodes, "nodes"].values,
                carrier=generator,
                p_nom_extendable=False,
                capital_cost=costs.at[generator, "capital_cost"],
                marginal_cost=costs.at[generator, "marginal_cost"],
                efficiency=costs.at[generator, "efficiency"],
                efficiency2=co2_intensity * (1 - capture_rate),
                efficiency3=co2_intensity * capture_rate,
                lifetime=costs.at[generator, "lifetime"],
            )

        # Else add regular conventional power plants
        else:
            n.add(
                "Link",
                nodes + " " + generator,
                bus0=carrier_nodes,
                bus1=nodes,
                bus2="co2 atmosphere",
                marginal_cost=costs.at[generator, "marginal_cost"],
                capital_cost=costs.at[generator, "capital_cost"],
                p_nom_extendable=False,
                carrier=generator,
                efficiency=costs.at[generator, "efficiency"],
                efficiency2=costs.at[carrier, "CO2 intensity"],
                lifetime=costs.at[generator, "lifetime"],
            )


def add_regional_lignite_tyndp(
    n: pypsa.Network,
    costs: pd.DataFrame,
    pop_layout: pd.DataFrame,
    regions: dict[str, list[str]],
) -> None:
    """
    Add a bus and generator per lignite price region.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    costs : pd.DataFrame
        DataFrame containing cost and technical parameters for different technologies.
    pop_layout : pd.DataFrame
        DataFrame with population layout data, used to map nodes to countries.
    regions : dict[str, list[str]]
        Mapping of lignite price regions to country codes.

    Returns
    -------
    None
        Modifies the network object in-place by adding regional lignite buses and generators.
    """
    region_country = pd.Series(regions).explode()
    country_to_bus = pd.Series(
        region_country.index + " lignite", index=region_country.values
    )

    links_i = n.links.query(
        "bus0 == 'EU lignite' and not carrier.str.startswith('other-non-res')"
    ).index

    bus0 = n.links.loc[links_i, "bus1"].map(pop_layout.ct).map(country_to_bus)
    if bus0.isna().any():
        raise ValueError(
            f"No lignite price region for {bus0.index[bus0.isna()].tolist()}"
        )
    buses = pd.Index(regions) + " lignite"

    n.add("Bus", buses, location=list(regions), carrier="lignite", unit="MWh_th")
    n.add(
        "Generator",
        buses,
        bus=buses,
        carrier="lignite",
        p_nom_extendable=True,
        marginal_cost=costs.loc["lignite-" + pd.Index(regions), "fuel"].values,
    )
    n.links.loc[links_i, "bus0"] = bus0


def add_other_res_tyndp(
    n: pypsa.Network,
    costs: pd.DataFrame,
    pop_layout: pd.DataFrame,
    spatial: SimpleNamespace,
    options: dict,
) -> None:
    """
    Add Other RES technologies to the network. This includes two groups of plants:
    * Small Biomass
    * Geothermal, Marine, Waste, Not defined

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    costs : pd.DataFrame
        DataFrame containing cost and technical parameters for different technologies.
    pop_layout : SimpleNamespace.
        Namespace containing spatial information for different carriers,
        including nodes and locations.
    spatial : SimpleNamespace
        Namespace containing spatial information for different carriers,
        including nodes and locations.
    options : dict
        Configuration dictionary containing settings for the model.

    Returns
    -------
    None
        Modifies the network object in-place by adding TYNDP Other RES components.
    """
    logger.info("Add Other RES from TYNDP.")

    nodes = pop_layout.index

    # Add biomass components to the model incl. biomass bus
    # TODO: refactor with add_carrier_buses both here and in add_biomass
    if options["biomass"]:
        n.add(
            "Bus",
            spatial.biomass.nodes,
            location=spatial.biomass.locations,
            carrier="solid biomass",
            unit="MWh_LHV",
        )

        # Add Other RES Biomass as Links
        n.add(
            "Link",
            nodes + " other-res-biomass",
            bus0=spatial.biomass.df.loc[nodes, "nodes"].values,
            bus1=nodes,
            carrier="other-res-biomass",
            p_nom_extendable=False,
            efficiency=costs.at["central solid biomass CHP", "efficiency"],
            marginal_cost=-costs.at["solid biomass", "fuel"],
        )

    # Add Other RES Mix as Generators
    n.add(
        "Generator",
        nodes + " other-res-mix",
        bus=nodes,
        carrier="other-res-mix",
        p_nom_extendable=False,
    )


def add_generation(
    n: pypsa.Network,
    costs: pd.DataFrame,
    pop_layout: pd.DataFrame,
    conventionals: dict[str, str],
    tyndp_conventionals: dict[str, str],
    spatial: SimpleNamespace,
    options: dict,
    cf_industry: dict,
    cost_factors: dict,
    pemmdb_capacities: pd.DataFrame | None = None,
) -> None:
    """
    Add conventional electricity generation to the network.

    Creates links between carrier buses and demand nodes for conventional generators,
    including their efficiency, costs, and CO2 emissions.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object
    costs : pd.DataFrame
        DataFrame containing cost and technical parameters for different technologies
    pop_layout : pd.DataFrame
        DataFrame with population layout data, used for demand nodes
    conventionals : Dict[str, str]
        Dictionary mapping generator types to their energy carriers
        e.g., {'OCGT': 'gas', 'CCGT': 'gas', 'coal': 'coal'}
    tyndp_conventionals : Dict[str, str]
        Dictionary mapping TYNDP conventional generation technologies to their energy carriers
    spatial : SimpleNamespace
        Namespace containing spatial information for different carriers,
        including nodes and locations
    options : dict
        Configuration dictionary containing settings for the model
    cf_industry : dict
        Dictionary of industrial conversion factors, needed for carrier buses
    cost_factors : dict
        Marginal cost factors by carrier from ``adjustments``, applied to the fuel cost subtracted from Other Non-RES price bands
    pemmdb_capacities: pd.DataFrame | None
        Dataframe containing PEMMDB capacities including Other Non-RES price band information

    Returns
    -------
    None
        Modifies the network object in-place by adding generation components

    Notes
    -----
    - Costs (VOM and fixed) are given per MWel and automatically adjusted by efficiency
    - CO2 emissions are tracked through a link to the 'co2 atmosphere' bus
    - Generator lifetimes are considered in the capital cost calculation
    """
    logger.info("Adding electricity generation")

    nodes = pop_layout.index

    for generator, carrier in conventionals.items():
        carrier_nodes = vars(spatial)[carrier].nodes

        add_carrier_buses(
            n=n,
            carrier=carrier,
            costs=costs,
            spatial=spatial,
            options=options,
            cf_industry=cf_industry,
        )

        n.add(
            "Link",
            nodes + " " + generator,
            bus0=carrier_nodes,
            bus1=nodes,
            bus2="co2 atmosphere",
            marginal_cost=costs.at[generator, "efficiency"]
            * costs.at[generator, "VOM"],  # NB: VOM is per MWel
            capital_cost=costs.at[generator, "efficiency"]
            * costs.at[generator, "capital_cost"],  # NB: fixed cost is per MWel
            p_nom_extendable=True,
            carrier=generator,
            efficiency=costs.at[generator, "efficiency"],
            efficiency2=costs.at[carrier, "CO2 intensity"],
            lifetime=costs.at[generator, "lifetime"],
        )

    # add coal power plants with CC
    if options["coal_cc"]:
        efficiency_cc = (
            costs.at["coal", "efficiency"]
            - (
                costs.at["biomass CHP capture", "electricity-input"]
                + costs.at["biomass CHP capture", "compression-electricity-input"]
            )
            * costs.at["coal", "CO2 intensity"]
        )

        logger.info("Adding coal generation with carbon capture.")
        n.add(
            "Link",
            spatial.nodes,
            suffix=" coal CC",
            bus0=spatial.coal.nodes,
            bus1=spatial.nodes,
            bus2="co2 atmosphere",
            bus3=spatial.co2.nodes,
            marginal_cost=costs.at["coal", "efficiency"]
            * costs.at["coal", "VOM"],  # NB: VOM is per MWel
            capital_cost=costs.at["coal", "efficiency"]
            * costs.at["coal", "capital_cost"]
            + costs.at["biomass CHP capture", "capital_cost"]
            * costs.at["coal", "CO2 intensity"],  # NB: fixed cost is per MWel
            p_nom_extendable=True,
            carrier="coal",
            efficiency=efficiency_cc,
            efficiency2=costs.at["coal", "CO2 intensity"]
            * (1 - costs.at["biomass CHP capture", "capture_rate"]),
            efficiency3=costs.at["coal", "CO2 intensity"]
            * costs.at["biomass CHP capture", "capture_rate"],
            lifetime=costs.at["coal", "lifetime"],
        )

    # Add TYNDP conventional power plants
    # TODO: review how to use AC buses as nodes with pop_layout index used for spatial
    add_thermal_generation_tyndp(
        n=n,
        costs=costs,
        nodes=nodes,
        tyndp_conventionals=tyndp_conventionals,
        spatial=spatial,
        options=options,
        cf_industry=cf_industry,
        pemmdb_capacities=pemmdb_capacities,
        cost_factors=cost_factors,
    )


def _add_pu_profiles(
    comp_t: dict[str, pd.DataFrame], p_min_pu: pd.DataFrame, p_max_pu: pd.DataFrame
) -> None:
    """
    Safely add new per unit profiles while safeguarding against profiles with only default values.
    """
    # Drop columns that are all zeros (default-value)
    p_min_pu = p_min_pu.loc[:, (p_min_pu != 0.0).any()]
    # Drop columns that are all ones (default-value)
    p_max_pu = p_max_pu.loc[:, (p_max_pu != 1.0).any()]

    _add_new_profiles_to_existing(
        component_t=comp_t, attr="p_min_pu", new_profiles=p_min_pu
    )
    _add_new_profiles_to_existing(
        component_t=comp_t, attr="p_max_pu", new_profiles=p_max_pu
    )


def _add_other_non_res_capacities(
    n: pypsa.Network,
    pemmdb_capacities: pd.DataFrame,
    pemmdb_profiles: pd.DataFrame,
    tech: str,
    group_conventionals: bool,
) -> None:
    """
    Add PEMMDB capacities and profiles to Other Non-RES price band components.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    pemmdb_capacities : pd.DataFrame
        All PEMMDB capacities.
    pemmdb_profiles : pd.DataFrame
        All PEMMDB must-run and availability profiles.
    tech : str
        Other Non-RES price band to be added to the network.
    group_conventionals : bool
        Whether TYNDP conventional carriers are aggregated into higher level groups.

    Returns
    -------
    None
        Modifies the network object in-place by adding Other Non-RES capacities and profiles.
    """

    tech_i = n.links.query("carrier == @tech").index
    if tech_i.empty:
        return

    # Capacities
    ############
    # Filter for capacities and add to the network
    id_col = "open_tyndp_type" if group_conventionals else "index_carrier"
    caps = (
        pemmdb_capacities.query(f"{id_col} == @tech")
        .reset_index()
        .assign(price_band=_other_non_res_link_names)
        .set_index("price_band")
    )["p_nom"]
    # Existing capacities are given in MWel, hence we need to convert to MWth
    n.links.loc[tech_i, "p_nom"] = (
        caps.reindex(tech_i).fillna(0.0).div(n.links.loc[tech_i, "efficiency"])
    )

    # Profiles
    ##########
    # Filter for profiles
    profiles = pemmdb_profiles.query(f"{id_col} == @tech").assign(
        link_index=_other_non_res_link_names
    )
    p_min_pu = profiles.pivot_table(
        values="p_min_pu", index="time", columns="link_index"
    ).reindex(tech_i, axis=1, fill_value=0.0)

    p_max_pu = profiles.pivot_table(
        values="p_max_pu", index="time", columns="link_index"
    ).reindex(tech_i, axis=1, fill_value=1.0)

    _add_pu_profiles(comp_t=n.links_t, p_min_pu=p_min_pu, p_max_pu=p_max_pu)


def _format_dsr_names(df: pd.DataFrame) -> pd.Series:
    """
    Format generator names for PEMMDB DSR price bands.

    The names are formatted as: "bus-index_carrier", e.g., "DE00-dsr-4h-50eur".
    """

    return df["bus"].astype(str) + "-" + df["index_carrier"].astype(str)


def _add_dsr_components(
    n: pypsa.Network,
    pemmdb_capacities: pd.DataFrame,
    pemmdb_profiles: pd.DataFrame,
) -> None:
    """
    Add PEMMDB DSR price bands as non-extendable generators.

    DSR is represented as dispatchable avoided load on the electricity bus,
    following a price-band structure analogous to market demand bids.
    """

    caps = pemmdb_capacities.query("carrier == 'dsr' and unit == 'MW'").reset_index()
    if caps.empty:
        return

    if "dsr" not in n.carriers.index:
        n.add("Carrier", "dsr", nice_name="Demand Side Response")

    caps = caps.assign(name=lambda df: _format_dsr_names(df)).set_index("name")

    n.add(
        "Generator",
        caps.index,
        bus=caps["bus"].astype(str).values,
        carrier="dsr",
        p_nom=caps["p_nom"].values,
        p_nom_extendable=False,
        p_min_pu=0.0,
        marginal_cost=caps["price"].values,
        capital_cost=0.0,
    )
    n.components.generators.static.loc[caps.index, "pemmdb_hours"] = (
        caps["hours"].astype(float).values
    )

    profiles = pemmdb_profiles.query("carrier == 'dsr'")
    if not profiles.empty:
        profiles = profiles.assign(name=lambda df: _format_dsr_names(df))
        unmatched = pd.Index(profiles["name"].unique()).difference(caps.index)
        if not unmatched.empty:
            logger.warning(
                f"{len(unmatched)} PEMMDB DSR availability profiles have no matching capacity and are discarded, "
                f"e.g. {unmatched[:5].tolist()}. These price bands fall back to the default availability."
            )
        p_min_pu = profiles.pivot_table(
            values="p_min_pu", index="time", columns="name"
        ).reindex(caps.index, axis=1, fill_value=0.0)
        p_max_pu = profiles.pivot_table(
            values="p_max_pu", index="time", columns="name"
        ).reindex(caps.index, axis=1, fill_value=1.0)
        _add_pu_profiles(comp_t=n.generators_t, p_min_pu=p_min_pu, p_max_pu=p_max_pu)

    remove_zero_capacity_non_extendable(
        n, carriers=["dsr"], component_types={"Generator"}
    )


def _add_conventional_thermal_capacities(
    n: pypsa.Network,
    pemmdb_capacities: pd.DataFrame,
    pemmdb_profiles: pd.DataFrame,
    tyndp_conventional_thermals: list[str],
    nuclear_profiles: pd.DataFrame | None,
    group_conventionals: bool,
    must_run_penalty: float,
) -> None:
    """
    Add PEMMDB capacities and profiles to conventional thermal generation assets in the network.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    pemmdb_capacities : pd.DataFrame
        All PEMMDB capacities.
    pemmdb_profiles : pd.DataFrame
        All PEMMDB must-run and availability profiles.
    tyndp_conventional_thermals : list[str]
        List of TYNDP conventional thermal technologies that were added to the network.
    nuclear_profiles : pd.DataFrame | None
        DataFrame containing the availability profiles of nuclear power plants.
    group_conventionals : bool
        Whether TYNDP conventional carriers are aggregated into higher level groups.
    must_run_penalty : float
        Penalty in EUR per MWh_e below the PEMMDB must-run. 0 keeps the must-run as a hard constraint.

    Returns
    -------
    None
        Modifies the network object in-place by adding conventional thermal capacities and profiles.
    """
    logger.info(
        "Adding PEMMDB capacities and profiles to conventional thermal generation assets."
    )

    for tech in tyndp_conventional_thermals:
        if "other-non-res" in tech:
            _add_other_non_res_capacities(
                n, pemmdb_capacities, pemmdb_profiles, tech, group_conventionals
            )
            continue

        # Capacities
        ############
        # Get indices for this technology
        tech_i = n.links.query("carrier == @tech").index
        if tech_i.empty:
            continue
        bus = n.links.loc[tech_i, "bus1"]

        # Filter for capacities and add to the network
        caps = pemmdb_capacities.query("index_carrier == @tech")["p_nom"]
        # Existing capacities are given in MWel, hence we need to convert to MWth
        n.links.loc[tech_i, "p_nom"] = (
            bus.map(caps).fillna(0.0).div(n.links.loc[tech_i, "efficiency"])
        )

        # Profiles
        ##########

        # Filter for profiles, matched to links via their bus as H2 links are named "<bus> H2 Z2 <tech>"
        profiles = pemmdb_profiles.query("index_carrier == @tech")
        p_min_pu = (
            profiles.pivot_table(values="p_min_pu", index="time", columns="bus")
            .reindex(columns=bus, fill_value=0.0)
            .set_axis(tech_i, axis=1)
        )
        p_max_pu = (
            profiles.pivot_table(values="p_max_pu", index="time", columns="bus")
            .reindex(columns=bus, fill_value=1.0)
            .set_axis(tech_i, axis=1)
        )

        # Cap the profiles with the availability profiles, accounting for maintenance schedules and forced outages.
        # Only nuclear has one; all other technologies have availability 1, which leaves the profiles unchanged.
        if tech == "nuclear" and nuclear_profiles is not None:
            # Fall back to the country profile for nodes aggregated in the dashboards (e.g. IT in 2050)
            profile_bus = bus.where(
                bus.isin(nuclear_profiles.columns), bus.map(n.buses.country)
            )
            availability = nuclear_profiles.reindex(columns=profile_bus).set_axis(
                tech_i, axis=1
            )
            # fmin ignores NaN, so links without availability profile keep their PEMMDB profiles
            p_min_pu = np.fmin(p_min_pu, availability.reindex_like(p_min_pu))
            p_max_pu = np.fmin(p_max_pu, availability.reindex_like(p_max_pu))

        _add_pu_profiles(comp_t=n.links_t, p_min_pu=p_min_pu, p_max_pu=p_max_pu)

        if must_run_penalty > 0:
            n.links.loc[tech_i, "must_run_penalty"] = must_run_penalty

    # Remove non-expandable assets with no capacity
    remove_zero_capacity_non_extendable(
        n, carriers=tyndp_conventional_thermals, component_types={"Link"}
    )


def _add_electrolyzer_capacities(
    n: pypsa.Network,
    pemmdb_capacities: pd.DataFrame,
    p2g_shares: pd.DataFrame,
) -> None:
    """
    Add existing onshore and offshore electrolyzer capacities from PEMMDB.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    pemmdb_capacities : pd.DataFrame
        All PEMMDB capacities.
    p2g_shares : pd.DataFrame
        Share of the total electrolyser capacity per `bus0` and `bus1` pair.

    Returns
    -------
    None
        Modifies the network object in-place by adding the electrolyzer capacities.
    """
    logger.info("Adding PEMMDB capacities to onshore and offshore electrolyzers.")

    # Get indices for this technology
    electrolyser_i = n.links.query(
        "carrier == 'H2 Electrolysis' and not index.str.contains('DRES|SRES')"
    ).index
    if electrolyser_i.empty:
        return

    # Filter for capacities and add to the network. PEMMDB reports separate
    # Z1/Z2 (and SRES/DRES) "h2-electrolysis" capacities per bus; match each
    # electrolyser link to its own zone's capacity (SRES/DRES are handled
    # separately, see `add_h2_dres_tyndp and add_h2_sres_tyndp`).
    base = pemmdb_capacities.query(
        "carrier == 'H2 Electrolysis' and open_tyndp_type == 'h2-electrolysis'"
    )
    caps_z1 = base.query("index_carrier.str.endswith('Z1')")["p_nom"]
    caps_z2 = base.query("index_carrier.str.endswith('Z2')")["p_nom"]

    z1_i = electrolyser_i[electrolyser_i.str.contains(" Z1 ")]
    z2_i = electrolyser_i[electrolyser_i.str.contains(" Z2 ")]
    share = (
        n.links.loc[z2_i, ["bus0", "bus1"]]
        .join(p2g_shares.set_index(["bus0", "bus1"]).share, on=["bus0", "bus1"])
        .share
    )
    n.links.loc[z1_i, "p_nom"] = n.links.loc[z1_i, "bus0"].map(caps_z1).fillna(0.0)
    n.links.loc[z2_i, "p_nom"] = (
        n.links.loc[z2_i, "bus0"].map(caps_z2).fillna(0.0) * share
    )
    n.links.loc[electrolyser_i, "p_nom_extendable"] = False
    remove_zero_capacity_non_extendable(
        n,
        carriers=[
            "H2 Electrolysis",
        ],
        component_types={"Link"},
    )


def _add_h2_dres_capacities(
    n: pypsa.Network,
    pemmdb_capacities: pd.DataFrame,
    dres_carriers: list[str],
    p2g_shares: pd.DataFrame,
) -> None:
    """
    Connect DRES generators to the DRES bus of their node and add existing DRES
    electrolyser capacities from PEMMDB.

    PEMMDB reports DRES per node, so for nodes with several H2 Z2 zones, electrolyser
    capacities are split by the share of P2G e-market capacity of each zone.
    In TYNDP 2026, this only includes SK. DRES buses without generators and electrolysers are removed.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    pemmdb_capacities : pd.DataFrame
        All PEMMDB capacities.
    dres_carriers : list[str]
        TYNDP DRES generator carriers.
    p2g_shares : pd.DataFrame
        Share of the total electrolyser capacity per `bus0` and `bus1` pair.

    Returns
    -------
    None
        Modifies the network object in-place by adding the DRES electrolyzer capacities.
    """
    logger.info(
        "Adding DRES generators to the DRES buses and PEMMDB capacities to DRES electrolyzers."
    )

    dres = n.buses.query("carrier == 'AC_DRES'")

    # Drop empty DRES generator assets and move to DRES bus
    remove_zero_capacity_non_extendable(
        n, carriers=dres_carriers, component_types={"Generator"}
    )
    gens_i = n.generators.query("carrier in @dres_carriers").index
    n.generators.loc[gens_i, "bus"] += " DRES"

    # Get indices for this technology
    electrolyser_i = n.links.query("bus0 in @dres.index").index
    if electrolyser_i.empty:
        return

    # Filter for capacities, split them using shares and add to the network
    links = n.links.loc[electrolyser_i]
    zone_caps = links.bus1.map(p2g_shares.groupby("bus1").p_nom.sum()).fillna(0.0)
    share = (zone_caps / zone_caps.groupby(links.bus0).transform("sum")).fillna(
        1 / links.groupby("bus0").bus0.transform("size")
    )
    caps = (
        pemmdb_capacities.query("index_carrier == 'H2 Electrolysis DRES Z2'")
        .p_nom.groupby(level=0)
        .sum()
    )
    missing = caps[caps.gt(0) & ~caps.index.isin(dres.location)]
    if not missing.empty:
        logger.warning(
            f"Dropping {missing.sum():.0f} MW of DRES electrolyser capacities "
            f"without DRES bus: {missing.index.tolist()}"
        )

    n.links.loc[electrolyser_i, "p_nom"] = (
        links.bus0.map(dres.location).map(caps).fillna(0.0) * share
    )

    # Fix capacities and remove empty assets
    n.links.loc[electrolyser_i, "p_nom_extendable"] = False
    remove_zero_capacity_non_extendable(
        n,
        carriers=["H2 Electrolysis"],
        component_types={"Link"},
    )
    n.remove("Bus", dres.index.difference(n.generators.bus).difference(n.links.bus0))


def _add_h2_sres_profiles(
    n: pypsa.Network,
    gens_i: pd.Index,
    electrolyser_i: pd.Index,
) -> None:
    """
    Add SRES links profiles to the network.
    SRES generation can be supplied to the H2 electrolysers and the e-market node.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    gens_i : pd.Index
        Index of SRES generators.
    electrolyser_i : pd.Index
        Index of SRES electrolysers.

    Returns
    -------
    None
        Modifies the network object in-place by adding SRES electrolyser and grid connection profiles.
    """
    gens = n.generators.loc[gens_i]
    gens_p_nom = gens.groupby("bus").p_nom.sum()
    electrolyser_p_nom = (
        n.links.loc[electrolyser_i].set_index("bus0").p_nom[gens_p_nom.index]
    )

    sres_supply = (
        n.generators_t.p_max_pu[gens_i].mul(gens.p_nom).T.groupby(gens.bus).sum().T
    )
    h2_supply = sres_supply.clip(upper=electrolyser_p_nom, axis=1)
    residual = sres_supply - h2_supply

    n.links.loc[gens_p_nom.index + " grid connection", "p_nom"] = gens_p_nom.values
    _add_new_profiles_to_existing(
        n.links_t,
        "p_max_pu",
        h2_supply.div(electrolyser_p_nom).add_suffix(" Electrolysis"),
    )
    _add_new_profiles_to_existing(
        n.links_t, "p_max_pu", residual.div(gens_p_nom).add_suffix(" grid connection")
    )


def _add_h2_sres_capacities(
    n: pypsa.Network,
    pemmdb_capacities: pd.DataFrame,
    sres_carriers: list[str],
) -> None:
    """
    Connect SRES generators to the SRES bus of their node and add existing SRES electrolyser capacities from PEMMDB.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    pemmdb_capacities : pd.DataFrame
        All PEMMDB capacities.
    sres_carriers : list[str]
        TYNDP SRES generator carriers.

    Returns
    -------
    None
        Modifies the network object in-place by adding the SRES electrolyser capacities.
    """
    logger.info(
        "Moving SRES generators to SRES bus and adding PEMMDB capacities to SRES electrolysers."
    )

    # Drop empty SRES generator assets and move to SRES bus
    remove_zero_capacity_non_extendable(
        n, carriers=sres_carriers, component_types={"Generator"}
    )
    gens_i = n.generators.query("carrier in @sres_carriers").index
    n.generators.loc[gens_i, "bus"] += " SRES"

    # Get indices for this technology
    electrolyser_i = n.links.query(
        "carrier == 'H2 Electrolysis' and index.str.contains('SRES')"
    ).index
    if electrolyser_i.empty:
        return

    # Filter for capacities and add to the network
    caps = pemmdb_capacities.query("index_carrier == 'H2 Electrolysis SRES Z2'")[
        "p_nom"
    ]
    n.links.loc[electrolyser_i, "p_nom"] = (
        n.links.loc[electrolyser_i, "bus0"].map(n.buses.location).map(caps).fillna(0.0)
    )

    # Fix capacities and remove empty assets
    n.links.loc[electrolyser_i, "p_nom_extendable"] = False
    remove_zero_capacity_non_extendable(
        n,
        carriers=["H2 Electrolysis"],
        component_types={"Link"},
    )

    _add_h2_sres_profiles(n, gens_i, electrolyser_i.intersection(n.links.index))


def _extract_inflows(
    inflows_t: xr.Dataset,
    hydro_tech: str,
    hydro_tech_i: pd.Index,
    name_sfx: str = "",
):
    """
    Extract inflows for a given hydro technology and planning horizon.

    Parameters
    ----------
    inflows_t : xr.Dataset
        Dataset with inflows time series for different hydro technologies.
    hydro_tech : str
        Name of the hydro technology added to the network.
    hydro_tech_i : pd.Index
        Index of network components associated with the hydro technology.
    name_sfx : str, optional
        String suffix added to the column name of the returned inflow Dataframe.

    Returns
    -------
    pd.DataFrame
        Hydro inflow profiles for all network nodes of the passed hydro technology.

    """
    try:
        return (
            inflows_t.sel(hydro_tech=hydro_tech, drop=True)
            .to_dataframe()
            .pivot_table(values="profile", index="time", columns="bus")
            .rename(columns=lambda x: f"{x} {hydro_tech}{name_sfx}")
            .reindex(hydro_tech_i, axis=1, fill_value=0.0)
        )

    except (KeyError, ValueError) as e:
        logger.warning(f"Error extracting inflows for {hydro_tech}: {e}")
        return


def _add_ror_capacities(
    n: pypsa.Network,
    pemmdb_capacities: pd.DataFrame,
    inflows_t: xr.Dataset,
) -> None:
    """
    Add generator capacities and inflows to Run-of-river hydropower units (hydro-ror).
    """
    tech = "hydro-ror"
    logger.debug(f"Adding {tech} PEMMDB capacities and inflows.")

    caps = pemmdb_capacities.query("carrier == @tech")["p_nom"]
    tech_i = n.generators.query("carrier == @tech").index

    if tech_i.empty:
        logger.warning(f"No components found for {tech}.")
        return

    # Set capacities
    n.generators.loc[tech_i, "p_nom"] = (
        n.generators.loc[tech_i, "bus"].map(caps).fillna(0.0)
    )

    # Process inflows
    inflows = _extract_inflows(
        inflows_t=inflows_t,
        hydro_tech=tech,
        hydro_tech_i=tech_i,
    )
    if inflows is None:
        return

    # Divide by capacity for p_max_pu inflow profile
    p_max_pu = (
        inflows.div(n.generators.loc[tech_i, "p_nom"], axis=1)
        .fillna(0.0)  # when capacity 0
        .clip(upper=1.0)  # clip at 1.0 assuming spillage
    )

    # Drop profiles that are all ones (default-value) or where capacity = 0
    p_max_pu = p_max_pu.loc[
        :, (p_max_pu != 1.0).any() & (n.generators.loc[tech_i, "p_nom"] > 0)
    ]

    # Add new profiles to the network
    _add_new_profiles_to_existing(n.generators_t, "p_max_pu", p_max_pu)


def _add_phs_inflows(
    n: pypsa.Network,
    inflows_t: xr.Dataset,
    tech: str,
) -> None:
    """
    Add inflows for store-based hydro technologies via additional generator.
    """
    tech_inflow = f"{tech}-inflows"
    gen_i = n.generators.query("carrier == @tech_inflow").index

    if gen_i.empty:
        logger.warning(f"No inflow generators found for carrier {tech_inflow}")
        return

    inflows = _extract_inflows(
        inflows_t=inflows_t,
        hydro_tech=tech,
        hydro_tech_i=gen_i,
        name_sfx="-inflows",
    )
    if inflows is None:
        return

    # Set generator capacities based on max inflows
    inflow_gen_caps = inflows.max(axis=0)
    n.generators.loc[gen_i, "p_nom"] = inflow_gen_caps

    # Calculate p_max_pu
    p_max_pu = inflows.div(inflow_gen_caps, axis=1).fillna(0.0)

    # Filter out constant profiles and zero capacities
    p_max_pu = p_max_pu.loc[:, (p_max_pu != 1.0).any() & (inflow_gen_caps > 0)]

    # Add new profiles to the network
    _add_new_profiles_to_existing(n.generators_t, "p_max_pu", p_max_pu)


def _add_hydro_store_capacities(
    n: pypsa.Network,
    pemmdb_capacities: pd.DataFrame,
    inflows_t: xr.Dataset,
    tech: str,
) -> None:
    """
    Add capacities and inflows to store-based hydro technologies.

    Parameters
    ----------
    tech : str
        Technology name, one of `HYDRO_STORE_TECHS`.
    """
    # check if technology has inflows
    has_inflows = "pure" not in tech

    logger.debug(
        f"Adding {tech} PEMMDB capacities" + (" and inflows" if has_inflows else "")
    )

    # Extract capacities
    p_nom_turbine = pemmdb_capacities.loc[
        (pemmdb_capacities["open_tyndp_type"] == f"{tech}-turbine")
        & (pemmdb_capacities["unit"] == "MW")
    ]["p_nom"]
    p_nom_pump = pemmdb_capacities.loc[
        (pemmdb_capacities["open_tyndp_type"] == f"{tech}-pump")
        & (pemmdb_capacities["unit"] == "MW")
    ]["p_nom"].abs()  # input pump capacities can be given in negative direction
    e_nom = pemmdb_capacities.loc[
        (pemmdb_capacities["carrier"] == tech) & (pemmdb_capacities["unit"] == "MWh")
    ].rename(index=lambda x: f"{x} {tech}")["e_nom"]

    # Set store capacities
    store_i = n.stores.query("carrier == @tech").index

    if not store_i.empty:
        n.stores.loc[store_i, "e_nom"] = (
            n.stores.loc[store_i, "bus"].map(e_nom).fillna(0.0)
        )

    # Set turbine and pump capacities
    turbine_i = n.links.loc[n.links.carrier == f"{tech}-turbine"].index
    pump_i = n.links.loc[n.links.carrier == f"{tech}-pump"].index

    if not turbine_i.empty:
        n.links.loc[turbine_i, "p_nom"] = (
            n.links.loc[turbine_i, "bus1"]
            .map(p_nom_turbine)
            .fillna(0.0)
            .div(
                n.links.loc[turbine_i, "efficiency"]
            )  # existing capacities are given in P_el
        )

    if not pump_i.empty:
        n.links.loc[pump_i, "p_nom"] = (
            n.links.loc[pump_i, "bus0"].map(p_nom_pump).fillna(0.0)
        )

    # Add inflows if applicable
    if has_inflows:
        _add_phs_inflows(n, inflows_t, tech)


def _add_hydro_constraints(n: pypsa.Network, constraints: pd.DataFrame) -> None:
    """
    Apply TYNDP hydro constraints as native component attributes.

    Turbine limits in MW on the electrical side become `p_max_pu` and
    `p_min_pu` of run-of-river Generators and turbine Links, clipped to
    the existing `p_max_pu`. Reservoir levels in p.u. of the energy capacity
    become `e_min_pu` and `e_max_pu` of the reservoir Stores. Constraints of
    components not in the network are dropped.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    constraints : pd.DataFrame
        Hourly constraints covering `n.snapshots`, with column levels
        `attribute`, `carrier` and `bus`.
    """
    constraints = constraints.loc[n.snapshots]
    for attribute, component, suffix, attr in [
        ("max_turb", "Generator", "", "p_max_pu"),
        ("min_turb", "Generator", "", "p_min_pu"),
        ("max_turb", "Link", "-turbine", "p_max_pu"),
        ("min_turb", "Link", "-turbine", "p_min_pu"),
        ("min_res", "Store", "", "e_min_pu"),
        ("max_res", "Store", "", "e_max_pu"),
    ]:
        if attribute not in constraints.columns.unique("attribute"):
            continue
        bound = constraints[attribute]
        bound.columns = [f"{bus} {carrier}{suffix}" for carrier, bus in bound.columns]
        static = n.components[component].static
        bound = bound.loc[:, bound.columns.isin(static.index)]
        if attr.startswith("p_"):
            p_nom = static.p_nom[bound.columns]
            if suffix == "-turbine":
                p_nom = p_nom * static.efficiency[bound.columns]
            p_max_pu = n.get_switchable_as_dense(
                component, "p_max_pu", inds=bound.columns
            )
            bound = bound.div(p_nom).clip(upper=p_max_pu)
        n.components[component].dynamic[attr][bound.columns] = bound


def _add_hydro_capacities(
    n: pypsa.Network,
    pemmdb_capacities: pd.DataFrame,
    hydro_inflows_fn: str,
    planning_horizon: int,
    hydro_constraints_fn: str | None,
) -> None:
    """
    Add existing hydro capacities and inflows from PEMMDB.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    pemmdb_capacities : pd.DataFrame
        All PEMMDB capacities.
    hydro_inflows_fn : str
        Path to file with hydro inflow profiles.
    planning_horizon : int
        Planning horizon for which hydro inflows should be added.
    hydro_constraints_fn : str | None
        Path to file with hourly hydro operational constraints. Not applied if None.

    Returns
    -------
    None
        Modifies the network object in-place by adding the hydro capacities and inflows.
    """
    logger.info("Adding PEMMDB capacities and inflows to hydro technologies.")

    # Load hydro inflows
    inflows_t = xr.open_dataset(hydro_inflows_fn).sel(year=planning_horizon, drop=True)

    _add_ror_capacities(n, pemmdb_capacities, inflows_t)
    for tech in HYDRO_STORE_TECHS:
        _add_hydro_store_capacities(n, pemmdb_capacities, inflows_t, tech)

    remove_zero_capacity_non_extendable(
        n,
        carriers=["hydro-ror"]
        + [
            f"{tech}{suffix}"
            for tech in HYDRO_STORE_TECHS
            for suffix in ["", "-turbine", "-pump", "-inflows"]
        ],
        component_types={"Generator", "Store", "Link"},
    )

    # Drop Storage buses that do not have a store connected to it anymore
    remove_disconnected_storage_buses(n, HYDRO_STORE_TECHS)

    if hydro_constraints_fn:
        constraints = pd.read_csv(
            hydro_constraints_fn, header=[0, 1, 2], index_col=0, parse_dates=True
        )
        _add_hydro_constraints(n, constraints)


def _add_smr_capacities(
    n: pypsa.Network,
    smr_capacities: pd.DataFrame,
    ramp_limits: bool,
) -> None:
    """
    Add existing SMR and SMR CC capacities and potential must-runs.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    smr_capacities : pd.DataFrame
        Existing SMR and SMR CC capacities.
    ramp_limits : bool
        Whether to add the TYNDP ramp limits to the SMR links.

    Returns
    -------
    None
        Modifies the network object in-place by adding the SMR and SMR CC capacities.
    """
    logger.info("Adding SMR and SMR CC capacities.")

    # SMR components
    smr_i = n.links.query("carrier.str.contains('SMR')").index

    # Only consider capacities of enabled SMR carriers
    smr_capacities = smr_capacities[
        smr_capacities.carrier.isin(n.links.loc[smr_i, "carrier"])
    ]
    missing = smr_capacities.index.difference(smr_i)
    if not missing.empty:
        raise ValueError(
            f"SMR capacities for components not in the network: {missing.tolist()}"
        )

    # Add capacities for SMR and SMR CC
    smr_caps = smr_capacities.p_nom
    n.links.loc[smr_i, ["p_nom", "p_nom_min"]] = smr_caps.reindex(smr_i)

    # add ramp limits
    if ramp_limits:
        ramp_attrs = ["ramp_limit_up", "ramp_limit_down"]
        n.links.loc[smr_i, ramp_attrs] = smr_capacities[ramp_attrs].reindex(smr_i)

    remove_zero_capacity_non_extendable(
        n,
        carriers=["SMR", "SMR CC"],
        component_types={"Link"},
    )


def _add_synfuel_capacities(
    n: pypsa.Network,
    synfuel_capacities: pd.DataFrame,
    carriers: dict[str, str],
) -> None:
    """
    Add H2 to synthetic fuel production capacities.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    synfuel_capacities : pd.DataFrame
        H2 to synthetic fuel link capacities.
    carriers : dict[str, str]
        Fossil carrier substituted by each synthetic fuel.

    Returns
    -------
    None
        Modifies the network object in-place by adding the synthetic fuel capacities.
    """
    logger.info("Adding H2 to synthetic fuel capacities.")

    production_carriers = [f"H2 to {fuel}" for fuel in carriers]
    synfuel_i = n.links.index[n.links.carrier.isin(production_carriers)]

    # Only consider capacities of synthetic fuels with a demand, i.e. with links in the network
    synfuel_capacities = synfuel_capacities[
        ("H2 to " + synfuel_capacities.fuel).isin(n.links.loc[synfuel_i, "carrier"])
    ]
    missing = synfuel_capacities.index.difference(synfuel_i)
    if not missing.empty:
        raise ValueError(
            f"Synthetic fuel capacities for components not in the network: {missing.tolist()}"
        )

    n.links.loc[synfuel_i, "p_nom"] = synfuel_capacities.p_nom.reindex(
        synfuel_i, fill_value=0.0
    )

    remove_zero_capacity_non_extendable(
        n,
        carriers=production_carriers,
        component_types={"Link"},
    )


def _add_h2_storage_capacities(
    n: pypsa.Network,
    h2_storage_capacities: pd.DataFrame,
) -> None:
    """
    Add existing H2 storage energy and charge/discharge capacities.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    h2_storage_capacities : pd.DataFrame
        Existing H2 storage energy and charge/discharge capacities.

    Returns
    -------
    None
        Modifies the network object in-place by adding the H2 storage capacities.
    """
    logger.info("Adding H2 storage capacities.")

    # H2 Store components
    h2_stores = n.stores.carrier.isin(["H2 cavern-storage", "H2 tank-storage"])
    h2_stores_i = n.stores[h2_stores].index
    # H2 charge/discharge Link components
    h2_chargers = n.links.carrier.isin(
        [
            "H2 cavern-storage charger",
            "H2 cavern-storage discharger",
            "H2 tank-storage charger",
            "H2 tank-storage discharger",
        ]
    )
    h2_chargers_i = n.links[h2_chargers].index

    # Only consider capacities of enabled H2 storage carriers
    flexibility_carriers = {"Daily": "H2 tank-storage", "Monthly": "H2 cavern-storage"}
    h2_storage_capacities = h2_storage_capacities[
        h2_storage_capacities.flexibility.map(flexibility_carriers).isin(
            n.stores.loc[h2_stores_i, "carrier"]
        )
    ]
    missing = pd.Index(h2_storage_capacities.bus).difference(h2_stores_i)
    if not missing.empty:
        raise ValueError(
            f"H2 storage capacities for components not in the network: {missing.tolist()}"
        )

    # Add capacities for H2 Stores and charge/discharge Links
    store_data = h2_storage_capacities.set_index("bus").reindex(h2_stores_i)
    link_caps = pd.concat(
        [
            h2_storage_capacities.set_index(
                h2_storage_capacities.bus + " charger"
            ).p_nom_charge,
            h2_storage_capacities.set_index(
                h2_storage_capacities.bus + " discharger"
            ).p_nom_discharge,
        ]
    )

    n.stores.loc[h2_stores_i, ["e_nom", "e_nom_min"]] = store_data.e_nom

    # Set link capacities
    link_caps = link_caps.reindex(h2_chargers_i)
    dischargers_i = h2_chargers_i[h2_chargers_i.str.contains("discharger")]
    link_caps[dischargers_i] = link_caps[dischargers_i].div(
        n.links.loc[dischargers_i, "efficiency"]
    )
    n.links.loc[h2_chargers_i, ["p_nom", "p_nom_min"]] = link_caps

    remove_zero_capacity_non_extendable(
        n,
        carriers=[
            "H2 cavern-storage",
            "H2 tank-storage",
            "H2 cavern-storage charger",
            "H2 tank-storage charger",
            "H2 cavern-storage discharger",
            "H2 tank-storage discharger",
        ],
        component_types={"Store", "Link"},
    )
    # Drop Storage buses that do not have a store connected to it anymore
    remove_disconnected_storage_buses(n, ["H2 cavern-storage", "H2 tank-storage"])


def _add_other_res_profiles(
    carrier: str,
    asset_i: pd.Index,
    component_df: pd.DataFrame,
    component_t: dict[str, pd.DataFrame],
    profiles: pd.DataFrame,
    attr: str = "p_set",
) -> None:
    """
    Add Other RES profiles to existing network for a given carrier and component.

    Parameters
    ----------
    carrier : str
        Carrier name for which to add the Other RES profile.
    asset_i : pd.Index
        Index names of associated network components for the given carrier.
    component_df : pd.DataFrame
        Static component Dataframe.
    component_t : dict[str, pd.DataFrame]
        Component dictionary containing time-dependent attributes for the given component.
    profiles : pd.DataFrame
        Dataframe containing the profiles to add to the network.
    attr : str
        Time-dependent attribute to write the profile to. ``p_set`` fixes the
        dispatch to the profile, ``p_max_pu`` only caps it.

    Returns
    -------
    None
        Modifies the network object in-place by adding the Other RES profiles.
    """

    profiles = profiles.query(f"index_carrier == '{carrier}'")

    if carrier == "other-res-biomass":
        # adjust other-res-biomass profiles for MW_th as they are implemented as links
        profiles = profiles.assign(
            p_set=lambda df: df.p_set.div(component_df.loc[asset_i].efficiency.iloc[0])
        )

    profile = (
        profiles.pivot_table(values="p_set", index="time", columns="bus")
        .rename(columns=lambda x: f"{x} {carrier}")
        .reindex(asset_i, axis=1, fill_value=0.0)
    )
    if attr == "p_max_pu":
        profile = profile.div(component_df.loc[asset_i, "p_nom"], axis=1)
    else:
        profile = profile.loc[:, (profile != 0.0).any()]

    _add_new_profiles_to_existing(
        component_t=component_t, attr=attr, new_profiles=profile
    )


def _add_other_res_capacities(
    n: pypsa.Network, pemmdb_capacities: pd.DataFrame, pemmdb_profiles: pd.DataFrame
) -> None:
    """
    Add existing Other RES capacities and fixed profiles to Other RES Biomass and Mix components.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    pemmdb_capacities : pd.DataFrame
        Existing PEMMDB capacities which includes `other-res-biomass` and `other-res-mix`.
    pemmdb_profiles : pd.DataFrame
        Fixed per unit PEMMDB generation profiles which includes `other-res-biomass` and `other-res-mix`.

    Returns
    -------
    None
        Modifies the network object in-place by adding the Other RES Biomass and Mix capacities.
    """
    logger.info("Adding Other RES capacities and fixed generation profiles.")

    # Other RES components
    or_biomass_i = n.links.query("carrier == 'other-res-biomass'").index
    or_mix_i = n.generators.query("carrier == 'other-res-mix'").index

    # Add capacities
    # Other RES Biomass
    or_biomass_caps = pemmdb_capacities[
        pemmdb_capacities.index_carrier == "other-res-biomass"
    ].p_nom
    # Existing capacities are given in MWel, hence we need to convert to MWth
    n.links.loc[or_biomass_i, ["p_nom", "p_nom_min"]] = (
        n.links.loc[or_biomass_i, "bus1"]
        .map(or_biomass_caps)
        .fillna(0.0)
        .div(n.links.loc[or_biomass_i, "efficiency"])
    )

    # Other RES Mix
    or_mix_caps = pemmdb_capacities[
        pemmdb_capacities.index_carrier == "other-res-mix"
    ].p_nom
    n.generators.loc[or_mix_i, ["p_nom", "p_nom_min"]] = (
        n.generators.loc[or_mix_i, "bus"].map(or_mix_caps).fillna(0.0)
    )

    # Add availability profiles
    # Other RES Biomass
    _add_other_res_profiles(
        carrier="other-res-biomass",
        asset_i=n.links.query("carrier == 'other-res-biomass' and p_nom > 0").index,
        component_df=n.links,
        component_t=n.links_t,
        profiles=pemmdb_profiles,
        attr="p_max_pu",
    )
    # Other RES Mix
    _add_other_res_profiles(
        carrier="other-res-mix",
        asset_i=n.generators.query("carrier == 'other-res-mix' and p_nom > 0").index,
        component_df=n.generators,
        component_t=n.generators_t,
        profiles=pemmdb_profiles,
    )

    # Remove non-expendable assets with no capacity
    remove_zero_capacity_non_extendable(
        n,
        carriers=["other-res-biomass", "other-res-mix"],
    )


def _add_battery_capacities(
    n: pypsa.Network,
    pemmdb_capacities: pd.DataFrame,
) -> None:
    """
    Add PEMMDB capacities for battery storages to existing assets in the network.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    pemmdb_capacities : pd.DataFrame
        All PEMMDB capacities.

    Returns
    -------
    None
        Modifies the network object in-place by adding battery capacities.
    """

    logger.info("Adding PEMMDB capacities to battery storage assets.")

    for carrier in ["battery", "home battery"]:
        stores_i = n.stores.query("carrier == @carrier").index
        if stores_i.empty:
            continue

        # All battery capacities
        battery_caps = pemmdb_capacities.query("carrier == @carrier")

        # Add store capacities
        caps = battery_caps.query("unit == 'MWh'")
        caps = caps.set_index(caps.index + " " + carrier)
        n.stores.loc[stores_i, "e_nom"] = caps.e_nom.reindex(stores_i, fill_value=0.0)
        n.stores.loc[stores_i, "e_nom_extendable"] = False

        # Add links capacities
        for suffix in ["charger", "discharger"]:
            tech = f"{carrier} {suffix}"
            links_i = n.links.query("carrier == @tech").index
            caps = battery_caps[battery_caps.index_carrier.str.endswith(f" {suffix}")]
            caps = caps.set_index(caps.index + " " + tech)

            # Adjust efficiencies with PEMMDB values
            n.links.loc[links_i, "efficiency"] = (
                caps.efficiency.reindex(links_i, fill_value=0.0) ** 0.5
            )

            # Set capacities
            p_nom = caps.p_nom.reindex(links_i, fill_value=0.0)
            if suffix == "discharger":
                p_nom = p_nom.div(n.links.loc[links_i, "efficiency"]).fillna(0.0)
            n.links.loc[links_i, "p_nom"] = p_nom

            n.links.loc[links_i, "p_nom_extendable"] = False

    remove_zero_capacity_non_extendable(
        n,
        carriers=[
            "battery",
            "battery charger",
            "battery discharger",
            "home battery",
            "home battery charger",
            "home battery discharger",
        ],
        component_types={"Store", "Link"},
    )
    # Drop Storage buses that do not have a store connected to it anymore
    remaining_stores = n.stores[
        n.stores.carrier.isin(["battery", "home battery"])
    ].bus.unique()
    idx = n.buses.loc[
        (n.buses.carrier.isin(["battery", "home battery"]))
        & ~n.buses.index.isin(remaining_stores)
    ].index
    n.remove("Bus", idx)


def add_existing_tyndp_capacities(
    n: pypsa.Network,
    pemmdb_capacities: pd.DataFrame,
    pemmdb_profiles: pd.DataFrame,
    smr_capacities: pd.DataFrame,
    h2_storage_capacities: pd.DataFrame,
    synfuel_capacities: pd.DataFrame | None,
    synfuel_carriers: dict[str, str],
    p2g_shares: pd.DataFrame,
    tyndp_renewable_carriers: list[str],
    tyndp_conventional_thermals: list[str],
    h2_topology_tyndp: bool,
    smr_ramp_limits: bool,
    tyndp_stores: list[str],
    costs: pd.DataFrame,
    profiles_pecd: dict[str, str],
    nuclear_profiles: pd.DataFrame | None,
    hydro_inflows_fn: str,
    hydro_constraints_fn: str | None,
    extendable_carriers: list | set,
    investment_year: int,
    enable_pemmdb_caps: bool,
    group_conventionals: bool,
    must_run_penalty: float,
) -> None:
    """
    Add existing TYNDP capacities, must-runs and availabilities to the network.
    For onshore wind and solar technologies, the generator components will additionally be attached to the model.

    The following TYNDP technologies are included:
      - conventional thermal generation (incl. H2 fuel-cells and turbines)
      - onshore wind and solar
      - hydro
      - demand side response (DSR)
      - electrolysers
      - other RES and other Non-RES
      - battery storages
      - SMR and SMR CC
      - H2 to synthetic fuel links

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    pemmdb_capacities : pd.DataFrame
        DataFrame containing all PEMMDB capacities.
    pemmdb_profiles : pd.DataFrame
        DataFrame containing all PEMMDB must-run and availability profiles.
    smr_capacities : pd.DataFrame
        DataFrame containing existing SMR capacities.
    h2_storage_capacities : pd.DataFrame
        DataFrame containing existing H2 storage capacities.
    synfuel_capacities : pd.DataFrame | None
        DataFrame containing H2 to synthetic fuel capacities.
    synfuel_carriers : dict[str, str]
        Fossil carrier substituted by each synthetic fuel.
    p2g_shares : pd.DataFrame
        P2G e-market capacities (`p_nom`) and shares (`share`) per `bus0` and `bus1` pair.
    tyndp_renewable_carriers : list[str]
        List of TYNDP renewable carriers.
    tyndp_conventional_thermals : list[str]
        List of TYNDP conventional thermal technologies that were added to the network.
    h2_topology_tyndp : bool
        Whether TYNDP H2 topology is modeled, so that existing capacities are added for associated components.
    smr_ramp_limits : bool
        Whether to add the TYNDP ramp limits to the SMR links.
    tyndp_stores : list[str]
        List of TYNDP storage technologies that were added to the network.
    costs : pd.DataFrame
        DataFrame containing the cost data.
    p2g_shares : pd.DataFrame
        DataFrame containing the shares of P2G capacities per H2Z2 zone.
    profiles_pecd : dict[str, str]
        Dictionary containing the paths to the PECD renewable profiles.
    nuclear_profiles : pd.DataFrame | None
        DataFrame containing the availability profiles of nuclear power plants.
    hydro_inflows_fn : str,
        Path to file with hydro inflow profiles.
    hydro_constraints_fn : str | None
        Path to file with hourly hydro operational constraints. Not applied if None.
    extendable_carriers : list[str] | set
        List of extendable renewable energy carriers.
    investment_year : int
        Year for which to add capacities and profiles.
    enable_pemmdb_caps : bool
        Whether to include PEMMDB capacities.
    group_conventionals : bool
        Whether TYNDP conventional carriers are aggregated into higher level groups.
    must_run_penalty : float
        Penalty in EUR per MWh_e below the PEMMDB must-run of conventional thermal power plants.
        0 keeps the must-run as a hard constraint.

    Returns
    -------
    None
        Modifies the network object in-place by adding information to the generation components.
    """

    if enable_pemmdb_caps:
        logger.info(
            "Adding PEMMDB capacities, must-runs and availabilities to components."
        )

        # Attach onwind/offwind and solar technologies and add existing capacities from PEMMDB
        tyndp_solar_wind = [
            c for c in tyndp_renewable_carriers if "solar" in c or "wind" in c
        ]

        if tyndp_solar_wind:
            ppl = pemmdb_capacities.query("carrier.isin(@tyndp_solar_wind)")

            if not ppl.empty:
                attach_wind_and_solar(
                    n=n,
                    costs=costs,
                    profile_filenames=profiles_pecd,
                    carriers=tyndp_solar_wind,
                    extendable_carriers=extendable_carriers,
                    planning_horizon=investment_year,
                )

                # Existing capacities from PEMMDB, set on every bin of a bus
                for car in tyndp_solar_wind:
                    gens_i = n.generators.index[n.generators.carrier == car]
                    caps = ppl.query("carrier == @car").groupby("bus").p_nom.sum()
                    lost = caps[~caps.index.isin(n.buses.index) & (caps > 0)]
                    if not lost.empty:
                        logger.warning(
                            f"Dropping {lost.sum():.0f} MW of {car} on buses not in "
                            f"the network ({', '.join(lost.index)})."
                        )
                    caps_i = n.generators.loc[gens_i, "bus"].map(caps).fillna(0.0)
                    n.generators.loc[gens_i, ["p_nom", "p_nom_min"]] = caps_i

        # Add existing hydro capacities and inflows from PEMMDB
        if [c for c in tyndp_renewable_carriers if c.startswith("hydro")]:
            _add_hydro_capacities(
                n=n,
                pemmdb_capacities=pemmdb_capacities,
                hydro_inflows_fn=hydro_inflows_fn,
                planning_horizon=investment_year,
                hydro_constraints_fn=hydro_constraints_fn,
            )

        # Add existing conventional thermal capacities from PEMMDB to already attached conventional technologies
        if tyndp_conventional_thermals:
            _add_conventional_thermal_capacities(
                n=n,
                pemmdb_capacities=pemmdb_capacities,
                pemmdb_profiles=pemmdb_profiles,
                tyndp_conventional_thermals=tyndp_conventional_thermals,
                nuclear_profiles=nuclear_profiles,
                group_conventionals=group_conventionals,
                must_run_penalty=must_run_penalty,
            )

        _add_dsr_components(
            n=n,
            pemmdb_capacities=pemmdb_capacities,
            pemmdb_profiles=pemmdb_profiles,
        )

        # Add existing battery capacities from PEMMDB to already attached storage components
        if {"battery", "home battery"} & set(tyndp_stores):
            _add_battery_capacities(
                n=n,
                pemmdb_capacities=pemmdb_capacities,
            )

        # Add existing electrolyzer capacities from PEMMDB to already attached electrolyzer components
        if h2_topology_tyndp:
            _add_h2_dres_capacities(
                n=n,
                pemmdb_capacities=pemmdb_capacities,
                dres_carriers=[c for c in tyndp_renewable_carriers if "-dres" in c],
                p2g_shares=p2g_shares,
            )
            _add_h2_sres_capacities(
                n=n,
                pemmdb_capacities=pemmdb_capacities,
                sres_carriers=[c for c in tyndp_renewable_carriers if "-sres" in c],
            )
            _add_electrolyzer_capacities(
                n=n,
                pemmdb_capacities=pemmdb_capacities,
                p2g_shares=p2g_shares,
            )

        # Add existing Other RES capacities from PEMMDB to already attached Other RES components
        if "other-res" in tyndp_renewable_carriers:
            _add_other_res_capacities(
                n=n,
                pemmdb_capacities=pemmdb_capacities,
                pemmdb_profiles=pemmdb_profiles,
            )

    # Add existing SMR, H2 storage and synthetic fuel capacities from SB inputs to already attached components
    if h2_topology_tyndp:
        logger.info("Adding SMR, SMR CC and H2 storage capacities.")
        _add_smr_capacities(
            n=n,
            smr_capacities=smr_capacities,
            ramp_limits=smr_ramp_limits,
        )
        _add_h2_storage_capacities(
            n=n,
            h2_storage_capacities=h2_storage_capacities,
        )
        if synfuel_capacities is not None:
            _add_synfuel_capacities(
                n=n,
                synfuel_capacities=synfuel_capacities,
                carriers=synfuel_carriers,
            )


def add_ammonia(
    n: pypsa.Network,
    costs: pd.DataFrame,
    pop_layout: pd.DataFrame,
    spatial: SimpleNamespace,
    cf_industry: dict,
) -> None:
    """
    Add ammonia synthesis, cracking, and storage infrastructure to the network.

    Creates the necessary components for an ammonia economy including Haber-Bosch
    synthesis plants, ammonia crackers, and storage facilities. Links are created
    between electricity, hydrogen, and ammonia buses.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object
    costs : pd.DataFrame
        Technology cost assumptions with MultiIndex columns containing
        'fixed', 'VOM', 'efficiency', 'lifetime', etc.
    pop_layout : pd.DataFrame
        Population layout data with index of location nodes
    spatial : SimpleNamespace
        Configuration object containing ammonia-specific spatial information
        with attributes:
        - nodes: list of ammonia bus nodes
        - locations: list of geographical locations
    cf_industry : dict
        Industry-specific conversion factors including
        'MWh_NH3_per_MWh_H2_cracker' for ammonia cracking efficiency
    logger : logging.Logger
        Logger object for output messages

    Returns
    -------
    None
        Modifies the network object in-place by adding ammonia-related components

    Notes
    -----
    The function adds several components:
    - NH3 carrier
    - Ammonia buses at specified locations
    - Haber-Bosch synthesis plants linking electricity, hydrogen, and ammonia
    - Ammonia crackers for converting back to hydrogen
    - Ammonia storage facilities
    """
    logger.info("Adding ammonia carrier with synthesis, cracking and storage")

    nodes = pop_layout.index

    n.add("Carrier", "NH3")

    n.add(
        "Bus", spatial.ammonia.nodes, location=spatial.ammonia.locations, carrier="NH3"
    )

    n.add(
        "Link",
        nodes,
        suffix=" Haber-Bosch",
        bus0=nodes,
        bus1=spatial.ammonia.nodes,
        bus2=nodes + " H2",
        p_nom_extendable=True,
        carrier="Haber-Bosch",
        efficiency=1 / costs.at["Haber-Bosch", "electricity-input"],
        efficiency2=-costs.at["Haber-Bosch", "hydrogen-input"]
        / costs.at["Haber-Bosch", "electricity-input"],
        capital_cost=costs.at["Haber-Bosch", "capital_cost"]
        / costs.at["Haber-Bosch", "electricity-input"],
        marginal_cost=costs.at["Haber-Bosch", "VOM"]
        / costs.at["Haber-Bosch", "electricity-input"],
        lifetime=costs.at["Haber-Bosch", "lifetime"],
    )

    n.add(
        "Link",
        nodes,
        suffix=" ammonia cracker",
        bus0=spatial.ammonia.nodes,
        bus1=nodes + " H2",
        p_nom_extendable=True,
        carrier="ammonia cracker",
        efficiency=1 / cf_industry["MWh_NH3_per_MWh_H2_cracker"],
        capital_cost=costs.at["Ammonia cracker", "capital_cost"]
        / cf_industry["MWh_NH3_per_MWh_H2_cracker"],  # given per MW_H2
        lifetime=costs.at["Ammonia cracker", "lifetime"],
    )

    # Ammonia Storage
    n.add(
        "Store",
        spatial.ammonia.nodes,
        suffix=" ammonia store",
        bus=spatial.ammonia.nodes,
        e_nom_extendable=True,
        e_cyclic=True,
        carrier="ammonia store",
        capital_cost=costs.at[
            "NH3 (l) storage tank incl. liquefaction", "capital_cost"
        ],
        lifetime=costs.at["NH3 (l) storage tank incl. liquefaction", "lifetime"],
    )


def add_hurdle_costs_tyndp(n: pypsa.Network, hurdle_costs: float) -> None:
    """
    Apply the TYNDP hurdle cost to the electricity and hydrogen grids.

    TYNDP charges a small uniform wheeling charge on the e-market, hydrogen
    and offshore grids to discourage loop flows. The TYNDP transmission links
    are unidirectional, so the charge is applied as a marginal cost on each
    link.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object to be modified
    hurdle_costs : float
        Hurdle cost in EUR/MWh.

    Returns
    -------
    None
        Modifies the network object in-place
    """
    links = n.links.index[n.links.carrier.isin(["DC", "H2 pipeline"])]
    assert (n.links.loc[links, "p_min_pu"] >= 0).all(), (
        "Hurdle costs require unidirectional transmission links (p_min_pu >= 0)."
    )
    n.links.loc[links, "marginal_cost"] = hurdle_costs

    logger.info(
        f"Applied hurdle costs of {hurdle_costs} EUR/MWh to {len(links)} "
        "electricity and hydrogen transmission links"
    )


def add_ev_tyndp(
    n: pypsa.Network,
    ev_demand_fn: str,
    ev_fleets_fn: str,
    avail_profile_fn: str,
    dsm_profile_fn: str,
    dsm: bool,
    v2g: bool,
) -> None:
    """
    Add the TYNDP EV fleets with their charging, V2G and battery components.

    Parameters
    ----------
    n : pypsa.Network
        Network to modify.
    ev_demand_fn : str
        Path to the driving demand per fleet in MW.
    ev_fleets_fn : str
        Path to the fleet parameters.
    avail_profile_fn : str
        Path to the availability per flexible fleet in p.u.
    dsm_profile_fn : str
        Path to the minimum state of charge per flexible fleet in p.u.
    dsm : bool
        Add the batteries of the flexible fleets as stores for demand-side
        management.
    v2g : bool
        Add V2G discharging of the flexible fleets, only if `dsm` is enabled.
    """
    fleets = pd.read_csv(ev_fleets_fn, index_col=0)
    p_set = pd.read_csv(ev_demand_fn, index_col=0, parse_dates=True)
    avail_profile = pd.read_csv(avail_profile_fn, index_col=0, parse_dates=True)
    dsm_profile = pd.read_csv(dsm_profile_fn, index_col=0, parse_dates=True)
    p_set, avail_profile, dsm_profile = (
        df.reindex(n.snapshots) for df in (p_set, avail_profile, dsm_profile)
    )

    grid_buses = (fleets["node"] + "RETE").where(
        fleets["segment"] == "Prosumer", fleets["node"]
    )
    in_network = grid_buses.isin(n.buses.index)
    fleets, grid_buses = fleets[in_network], grid_buses[in_network]
    carriers = "EV " + fleets["segment"] + " " + fleets["fleet"]
    flexible = fleets.index[fleets["fleet"] != "Fixed"] if dsm else pd.Index([])
    avail_profile = avail_profile.reindex(columns=flexible).reindex(
        columns=fleets.index, fill_value=1.0
    )

    n.add("Carrier", carriers.unique().tolist() + ["BEV charger"])
    n.add(
        "Bus",
        fleets.index,
        location=fleets["node"],
        country=fleets["node"].map(n.buses.country),
        carrier=carriers,
        unit="MWh_el",
    )
    n.add(
        "Link",
        fleets.index + " BEV charger",
        bus0=grid_buses.to_numpy(),
        bus1=fleets.index,
        carrier="BEV charger",
        p_nom=fleets["charge_p_nom"].to_numpy(),
        p_max_pu=avail_profile.add_suffix(" BEV charger"),
        efficiency=fleets["charge_efficiency"].to_numpy(),
        marginal_cost=fleets["use_of_system_charge"].to_numpy(),
    )
    n.add(
        "Load",
        fleets.index,
        bus=fleets.index,
        carrier=carriers,
        p_set=p_set[fleets.index],
    )

    if dsm:
        n.add(
            "Store",
            flexible,
            bus=flexible,
            carrier=carriers[flexible],
            e_nom=fleets.loc[flexible, "e_nom"],
            e_min_pu=dsm_profile[flexible],
            e_cyclic=True,
        )

        if v2g:
            v2g_fleets = fleets.loc[flexible].query("discharge_p_nom > 0")
            n.add("Carrier", "V2G")
            n.add(
                "Link",
                v2g_fleets.index + " V2G",
                bus0=v2g_fleets.index,
                bus1=grid_buses[v2g_fleets.index].to_numpy(),
                carrier="V2G",
                p_nom=v2g_fleets.eval(
                    "discharge_p_nom / discharge_efficiency"
                ).to_numpy(),
                p_max_pu=avail_profile[v2g_fleets.index].add_suffix(" V2G"),
                efficiency=v2g_fleets["discharge_efficiency"].to_numpy(),
                marginal_cost=v2g_fleets.eval(
                    "use_of_system_charge * discharge_efficiency"
                ).to_numpy(),
            )

    logger.info(
        f"Added {len(fleets)} TYNDP EV fleets, of which {len(flexible)} with DSM"
    )


def add_land_transport_oil_tyndp(
    n: pypsa.Network,
    costs: pd.DataFrame,
    spatial: SimpleNamespace,
    options: dict,
    cf_industry: dict,
    demand: float,
) -> None:
    """
    Add the TYNDP EU27 land transport oil demand as a flat load with its CO2
    emissions.

    Parameters
    ----------
    n : pypsa.Network
        Network to modify.
    costs : pd.DataFrame
        Technology costs, including the CO2 intensity of oil.
    spatial : SimpleNamespace
        Namespace with the oil supply nodes.
    options : dict
        Sector options.
    cf_industry : dict
        Industry configuration, used to add the oil carrier buses.
    demand : float
        Annual land transport oil demand in TWh.
    """
    add_carrier_buses(
        n=n,
        carrier="oil",
        costs=costs,
        spatial=spatial,
        options=options,
        cf_industry=cf_industry,
    )

    n.add(
        "Bus",
        "EU land transport oil",
        location="EU",
        carrier="land transport oil",
        unit="land transport",
    )
    n.add(
        "Load",
        "EU land transport oil",
        bus="EU land transport oil",
        carrier="land transport oil",
        p_set=demand * 1e6 / 8760,
    )
    n.add(
        "Link",
        "EU land transport oil",
        bus0=spatial.oil.nodes[0],
        bus1="EU land transport oil",
        bus2="co2 atmosphere",
        carrier="land transport oil",
        efficiency2=costs.at["oil", "CO2 intensity"],
        p_nom_extendable=True,
    )


def insert_electricity_distribution_grid(
    n: pypsa.Network,
    costs: pd.DataFrame,
    options: dict,
    pop_layout: pd.DataFrame,
    solar_rooftop_potentials_fn: str,
    ext_stores: list[str],
    tyndp_scenario: str | bool = False,
    wheeling_charges_fn: str = "",
    prosumer_demand_fn: str = "",
    prosumer_btm_demand_fn: str = "",
) -> None:
    """
    Insert electricity distribution grid components into the network.

    Adds low voltage buses, distribution grid links, rooftop solar potential,
    and home battery storage systems to the network. Also adjusts the connection
    points of various loads and distributed energy resources to the low voltage grid.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object to be modified
    costs : pd.DataFrame
        Technology cost assumptions with technologies as index and cost parameters
        as columns, including 'fixed' costs, 'lifetime', and component-specific
        parameters like 'efficiency'
    options : dict
        Configuration options containing at least:
        - transmission_efficiency: dict with distribution grid parameters
        - marginal_cost_storage: float for storage operation costs
    pop_layout : pd.DataFrame
        Population data per node with at least:
        - 'total' column containing population in thousands
        Index should match network nodes
    ext_stores : list[str]
        List of extendable Stores
    tyndp_scenario : str | bool, default False
        TYNDP scenario to follow the conventions of. If set, low voltage buses
        are suffixed 'RETE' and the distribution grid is modelled as two
        non-extendable unidirectional links priced with the TYNDP wheeling
        charges instead of one extendable bidirectional link.
    wheeling_charges_fn : str, optional
        Path to a CSV of per-node TYNDP wheeling charges (columns
        'e_market_to_prosumer'/'prosumer_to_e_market', €/MWh), only required
        when `tyndp_scenario` is set. It covers the nodes given in TYNDP as
        prosumer nodes input; nodes in `pop_layout` outside of it are skipped
        entirely (no low voltage bus/link, loads and other components stay
        on the main AC bus).
    prosumer_demand_fn : str, optional
        Path to a CSV of per-node TYNDP prosumer electricity demand (Native
        Demand). Only added when `tyndp_scenario` is set
        and a non-empty path is given; attached as its own `Load` on
        the low-voltage/`RETE` bus, on top of (not replacing) the market Load
        left on the main bus.
    prosumer_btm_demand_fn : str, optional
        Path to a CSV of per-node TYNDP prosumer behind-the-meter Fixed
        Demand. Only added when `tyndp_scenario` is set and available for a
        handful of nodes; added the same way as `prosumer_demand_fn`,
        as a second, separate `Load` on the same `RETE` bus (not summed
        with the Native Demand Load), matching how the TYNDP output
        dashboard itself keeps them as two distinct line items.

    Returns
    -------
    None
        Modifies the network object in-place by adding components

    Notes
    -----
    Components added to the network:
    - Low voltage buses for each node (all of `pop_layout` normally, or only
      the TYNDP prosumer nodes when `tyndp_scenario` is set)
    - Distribution grid links connecting high to low voltage
    - Rooftop solar potential based on population density
    - Home battery storage systems with separate charger/discharger links if `home battery` is included
      in electricity:extendable_carriers:Store

    The function also adjusts the connection points of loads like:
    - Regular electricity demand
    - Electric vehicles (BEV chargers and V2G)
    - Heat pumps
    - Resistive heaters
    - Micro-CHP units
    """

    nodes = pop_layout.index
    lv_suffix = "RETE" if tyndp_scenario else " low voltage"

    if tyndp_scenario:
        wheeling_charges = pd.read_csv(wheeling_charges_fn, index_col=0)
        missing = nodes.difference(wheeling_charges.index)
        if not missing.empty:
            logger.warning(
                f"TYNDP models no prosumer node for {len(missing)} node(s), "
                f"skipping electricity distribution grid for: {', '.join(missing)}"
            )
        nodes = nodes.intersection(wheeling_charges.index)

    n.add(
        "Bus",
        nodes + lv_suffix,
        location=nodes,
        carrier="low voltage",
        unit="MWh_el",
    )

    if tyndp_scenario:
        n.add(
            "Link",
            nodes + " electricity distribution grid",
            bus0=nodes,
            bus1=nodes + lv_suffix,
            p_nom=np.inf,
            carrier="electricity distribution grid",
            efficiency=1,
            marginal_cost=wheeling_charges.loc[nodes, "e_market_to_prosumer"].values,
        )
        n.add(
            "Link",
            nodes + " electricity distribution grid reverse",
            bus0=nodes + lv_suffix,
            bus1=nodes,
            p_nom=np.inf,
            carrier="electricity distribution grid",
            efficiency=1,
            marginal_cost=wheeling_charges.loc[nodes, "prosumer_to_e_market"].values,
        )

        if prosumer_demand_fn:
            prosumer_demand = pd.read_csv(
                prosumer_demand_fn, index_col=0, parse_dates=True
            ).reindex(n.snapshots)
            prosumer_nodes = nodes.intersection(prosumer_demand.columns)
            n.add(
                "Load",
                prosumer_nodes,
                suffix=lv_suffix + " prosumer",
                bus=prosumer_nodes + lv_suffix,
                carrier="electricity prosumer",
                p_set=prosumer_demand[prosumer_nodes],
            )
        if prosumer_btm_demand_fn:
            prosumer_btm_demand = pd.read_csv(
                prosumer_btm_demand_fn, index_col=0, parse_dates=True
            ).reindex(n.snapshots)
            btm_nodes = nodes.intersection(prosumer_btm_demand.columns)
            n.add(
                "Load",
                btm_nodes,
                suffix=lv_suffix + " prosumer btm",
                bus=btm_nodes + lv_suffix,
                carrier="electricity prosumer btm",
                p_set=prosumer_btm_demand[btm_nodes],
            )

        loads = n.loads.index[
            n.loads.carrier.str.contains("electric")
            & n.loads.bus.isin(nodes)
            & (n.loads.carrier != "electricity")
        ]
        n.loads.loc[loads, "bus"] += lv_suffix
    else:
        n.add(
            "Link",
            nodes + " electricity distribution grid",
            bus0=nodes,
            bus1=nodes + lv_suffix,
            p_nom_extendable=True,
            p_min_pu=-1,
            carrier="electricity distribution grid",
            efficiency=1,
            lifetime=costs.at["electricity distribution grid", "lifetime"],
            capital_cost=costs.at["electricity distribution grid", "capital_cost"],
        )

        # deduct distribution losses from electricity demand as these are included in total load
        # https://nbviewer.org/github/Open-Power-System-Data/datapackage_timeseries/blob/2020-10-06/main.ipynb
        if (
            efficiency := options["transmission_efficiency"]
            .get("electricity distribution grid", {})
            .get("efficiency_static")
        ) and "electricity distribution grid" in options["transmission_efficiency"][
            "enable"
        ]:
            logger.info(
                f"Deducting distribution losses from electricity demand: {np.around(100 * (1 - efficiency), decimals=2)}%"
            )
            n.loads_t.p_set.loc[:, n.loads.carrier == "electricity"] *= efficiency

        # this catches regular electricity load and "industry electricity" and
        # "agriculture machinery electric" and "agriculture electricity"
        loads = n.loads.index[
            n.loads.carrier.str.contains("electric") & n.loads.bus.isin(nodes)
        ]
        n.loads.loc[loads, "bus"] += lv_suffix

    bevs = n.links.index[(n.links.carrier == "BEV charger") & n.links.bus0.isin(nodes)]
    n.links.loc[bevs, "bus0"] += lv_suffix

    v2gs = n.links.index[(n.links.carrier == "V2G") & n.links.bus1.isin(nodes)]
    n.links.loc[v2gs, "bus1"] += lv_suffix

    hps = n.links.index[
        n.links.carrier.str.contains("heat pump") & n.links.bus1.isin(nodes)
    ]
    n.links.loc[hps, "bus1"] += lv_suffix

    rh = n.links.index[
        n.links.carrier.str.contains("resistive heater") & n.links.bus0.isin(nodes)
    ]
    n.links.loc[rh, "bus0"] += lv_suffix

    mchp = n.links.index[
        n.links.carrier.str.contains("micro gas") & n.links.bus1.isin(nodes)
    ]
    n.links.loc[mchp, "bus1"] += lv_suffix

    # attach TYNDP rooftop solar to low voltage bus
    rtsolar = n.generators.index[
        (n.generators.carrier == "solar-pv-rooftop") & n.generators.bus.isin(nodes)
    ]
    n.generators.loc[rtsolar, "bus"] += lv_suffix

    # set existing solar to cost of utility cost rather the 50-50 rooftop-utility
    solar = n.generators.index[
        (n.generators.carrier == "solar") & n.generators.bus.isin(nodes)
    ]
    n.generators.loc[solar, "capital_cost"] = costs.at["solar-utility", "capital_cost"]

    homeb_chargers = n.links.index[
        (n.links.carrier == "home battery charger") & n.links.bus0.isin(nodes)
    ]
    n.links.loc[homeb_chargers, "bus0"] += lv_suffix

    homeb_dischargers = n.links.index[
        (n.links.carrier == "home battery discharger") & n.links.bus1.isin(nodes)
    ]
    n.links.loc[homeb_dischargers, "bus1"] += lv_suffix

    fn = solar_rooftop_potentials_fn
    if len(fn) > 0:
        potential = pd.read_csv(fn, index_col=["bus", "bin"]).squeeze(axis=1)
        potential.index = potential.index.map(flatten) + " solar"

        n.add(
            "Generator",
            solar,
            suffix=" rooftop",
            bus=n.generators.loc[solar, "bus"] + lv_suffix,
            carrier="solar rooftop",
            p_nom_extendable=True,
            p_nom_max=potential.loc[solar],
            marginal_cost=n.generators.loc[solar, "marginal_cost"],
            capital_cost=costs.at["solar-rooftop", "capital_cost"],
            efficiency=n.generators.loc[solar, "efficiency"],
            p_max_pu=n.generators_t.p_max_pu[solar],
            lifetime=costs.at["solar-rooftop", "lifetime"],
        )

    if "home battery" in ext_stores:
        n.add("Carrier", "home battery")

        n.add(
            "Bus",
            nodes + " home battery",
            location=nodes,
            carrier="home battery",
            unit="MWh_el",
        )

        n.add(
            "Store",
            nodes + " home battery",
            bus=nodes + " home battery",
            location=nodes,
            e_cyclic=True,
            e_nom_extendable=True,
            carrier="home battery",
            capital_cost=costs.at["home battery storage", "capital_cost"],
            lifetime=costs.at["battery storage", "lifetime"],
        )

        n.add(
            "Link",
            nodes + " home battery charger",
            bus0=nodes + lv_suffix,
            bus1=nodes + " home battery",
            carrier="home battery charger",
            efficiency=costs.at["battery inverter", "efficiency"] ** 0.5,
            capital_cost=costs.at["home battery inverter", "capital_cost"],
            p_nom_extendable=True,
            lifetime=costs.at["battery inverter", "lifetime"],
        )

        n.add(
            "Link",
            nodes + " home battery discharger",
            bus0=nodes + " home battery",
            bus1=nodes + lv_suffix,
            carrier="home battery discharger",
            efficiency=costs.at["battery inverter", "efficiency"] ** 0.5,
            marginal_cost=costs.at["home battery storage", "marginal_cost"],
            p_nom_extendable=True,
            lifetime=costs.at["battery inverter", "lifetime"],
        )


def insert_gas_distribution_costs(
    n: pypsa.Network,
    costs: pd.DataFrame,
    options: dict,
) -> None:
    """
    Insert gas distribution grid costs into gas-consuming components.

    Adds distribution grid costs to decentralized gas boilers and micro-CHP units
    by increasing their capital costs. The additional cost is calculated as a factor
    of electricity distribution grid costs.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object to be modified
    costs : pd.DataFrame
        Technology cost assumptions with technologies as index and cost parameters
        as columns, must include 'electricity distribution grid' with 'fixed' costs
    options : dict
        Configuration options containing at least:
        - gas_distribution_grid_cost_factor: float
          Factor to multiply electricity distribution grid costs by

    Returns
    -------
    None
        Modifies the network object in-place by updating capital costs of gas
        components

    Notes
    -----
    The function adds distribution grid costs to:
    - Decentralized gas boilers (excluding urban central heating)
    - Micro-CHP units

    The additional cost is calculated by multiplying the electricity distribution
    grid fixed cost by the gas distribution grid cost factor.
    """
    f_costs = options["gas_distribution_grid_cost_factor"]

    logger.info(
        f"Inserting gas distribution grid with investment cost factor of {f_costs}"
    )

    capital_cost = costs.at["electricity distribution grid", "capital_cost"] * f_costs

    # Add costs to decentralized gas boilers
    gas_b = n.links.index[
        n.links.carrier.str.contains("gas boiler")
        & (~n.links.carrier.str.contains("urban central"))
    ]
    n.links.loc[gas_b, "capital_cost"] += capital_cost

    # Add costs to micro CHPs
    mchp = n.links.index[n.links.carrier.str.contains("micro gas")]
    n.links.loc[mchp, "capital_cost"] += capital_cost


def add_electricity_grid_connection(n, costs):
    carriers = ["onwind", "solar", "solar-hsat"]

    gens = n.generators.index[n.generators.carrier.isin(carriers)]

    name = next(
        c
        for c in ["distribution grid reinforcement", "electricity grid connection"]
        if c in costs.index
    )
    n.generators.loc[gens, "capital_cost"] += costs.at[name, "capital_cost"]


def add_h2_production_tyndp(
    n: pypsa.Network,
    nodes: pd.Index,
    buses_h2: pd.Index,
    costs: pd.DataFrame,
    spatial: SimpleNamespace,
    smr_fn: str,
    p2g_shares_fn: str,
    options: dict = {},
) -> None:
    """
    Add TYNDP electrolyzers for Z1 and Z2, and optionally add SMR, SMR CC and ATR.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    nodes : pd.Index
        Pandas Index of electricity node locations/nodes.
    buses_h2 : pd.Index
        Pandas Index of hydrogen nodes to which H2 production technologies will connect.
    costs : pd.DataFrame
        Technology cost assumptions.
    spatial : SimpleNamespace
        Namespace object with spatial nodes for different carriers such as `h2_tyndp`.
    smr_fn : str
        Path to CSV file containing prepped TYNDP SMR and SMR CC assets with efficiencies and VOM.
    p2g_shares_fn : str
        Path to CSV file containing P2G shares for each electrolyser link.
    options : dict, optional
        Dictionary of configuration options. Defaults to empty dict if not provided.
        Key options include:
        - SMR_cc : bool
        - SMR : bool
        - cc_fraction : float
        - ATR : bool
        - methanol : bool

    Returns
    -------
    None
        The function modifies the network object in-place by adding components.
    """

    country_map = spatial.h2_tyndp.df.country
    zone_country = country_map.reindex(buses_h2)
    country_to_bus = pd.Series(zone_country.index, index=zone_country.values)
    country_to_bus = country_to_bus[~country_to_bus.index.duplicated()]

    # Add electrolysis to Z1
    n.add(
        "Link",
        nodes.index + " H2 Z1 Electrolysis",
        bus0=nodes.index,
        bus1=nodes.country.map(country_to_bus).values,
        p_nom_extendable=True,
        carrier="H2 Electrolysis",
        efficiency=costs.at["electrolysis", "efficiency"],
        capital_cost=costs.at["electrolysis", "capital_cost"],
        lifetime=costs.at["electrolysis", "lifetime"],
        marginal_cost=costs.at["electrolysis", "marginal_cost"]
        * costs.at["electrolysis", "efficiency"],
    )

    # Add electrolysis to Z2
    p2g = pd.read_csv(p2g_shares_fn)
    network_buses = p2g[["bus0", "bus1"]].isin(n.buses.index).all(axis=1)
    if not network_buses.all():
        logger.info(
            f"Dropping electrolysis links with buses not in the network: "
            f"{(p2g.bus0 + ' -> ' + p2g.bus1)[~network_buses].tolist()}"
        )
    p2g = p2g[network_buses]
    n.add(
        "Link",
        p2g.bus0.values + "-" + p2g.bus1.values + " H2 Z2 Electrolysis",
        bus0=p2g.bus0.values,
        bus1=p2g.bus1.values,
        p_nom_extendable=True,
        carrier="H2 Electrolysis",
        efficiency=costs.at["electrolysis", "efficiency"],
        capital_cost=costs.at["electrolysis", "capital_cost"],
        lifetime=costs.at["electrolysis", "lifetime"],
        marginal_cost=costs.at["electrolysis", "marginal_cost"]
        * costs.at["electrolysis", "efficiency"],
    )

    smr_data = pd.read_csv(smr_fn, index_col=0)
    if not (invalid := smr_data.bus[~smr_data.bus.isin(spatial.h2_tyndp.nodes)]).empty:
        raise ValueError(f"TYNDP SMR assets at unknown H2 buses: {invalid.tolist()}")

    if options["SMR_cc"]:
        smr_cc = smr_data.query("carrier == 'SMR CC'")
        # TODO: this does currently only work for no gas spatial
        n.add(
            "Link",
            smr_cc.index,
            bus0=spatial.gas.nodes,
            bus1=smr_cc.bus,
            bus2="co2 atmosphere",
            bus3=spatial.co2.nodes,
            p_nom_extendable=False,
            carrier="SMR CC",
            efficiency=smr_cc.efficiency,
            efficiency2=costs.at["gas", "CO2 intensity"]
            * (1 - costs.at["SMR CC", "capture_rate"]),
            efficiency3=costs.at["gas", "CO2 intensity"]
            * costs.at["SMR CC", "capture_rate"],
            capital_cost=costs.at["SMR CC", "capital_cost"],
            marginal_cost=smr_cc.marginal_cost,
            lifetime=costs.at["SMR CC", "lifetime"],
        )

    if options["SMR"]:
        smr = smr_data.query("carrier == 'SMR'")
        # TODO: this does currently only work for no gas spatial
        n.add(
            "Link",
            smr.index,
            bus0=spatial.gas.nodes,
            bus1=smr.bus,
            bus2="co2 atmosphere",
            p_nom_extendable=False,
            carrier="SMR",
            efficiency=smr.efficiency,
            efficiency2=costs.at["gas", "CO2 intensity"],
            capital_cost=costs.at["SMR", "capital_cost"],
            marginal_cost=smr.marginal_cost,
            lifetime=costs.at["SMR", "lifetime"],
        )

    # TODO: add good technology assumptions for Methanol ATR (ATRM) to technology data
    if options["ATR"] and any(
        v if isinstance(v, bool) else any(v.values())
        for v in options["methanol"].values()
    ):
        add_carrier_buses(
            n=n, carrier="methanol", costs=costs, spatial=spatial, options=options
        )
        # TODO: this does currently only work for no methanol spatial
        n.add(
            "Link",
            buses_h2 + " ATR",
            bus0=spatial.methanol.nodes,
            bus1=buses_h2,
            bus2="co2 atmosphere",
            p_nom_extendable=True,
            carrier="ATR",
            efficiency=0.842,
            # Hos et al (2024), p.1129 https://www.sciencedirect.com/science/article/pii/S0360319923045123#bib37
            efficiency2=costs.at["methanolisation", "carbondioxide-input"],
            capital_cost=1047353.20,  # TODO: review cost assumptions for ATR
            # based on Figure 3 https://www.icf.com/insights/energy/comparing-costs-of-industrial-hydrogen-technologies#:~:text=The%20SMR%20and%20ATR%20based%20hydrogen%20plant%20production%20costs%20are,this%20case%2C%20resulting%20in%20a
            lifetime=costs.at["SMR", "lifetime"],  # assume same as SMR lifetime for now
        )


def add_h2_dres_tyndp(
    n: pypsa.Network,
    spatial: SimpleNamespace,
    buses_h2_z2: pd.Index,
    costs: pd.DataFrame,
    nodes: pd.DataFrame,
) -> None:
    """
    Adds TYNDP Z2 DRES electricity buses per node and electrolysers to
    each H2 Z2 zone of its country.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    spatial : SimpleNamespace
        Namespace object with spatial nodes for different carriers such as `h2_tyndp`.
    buses_h2_z2 : pd.Index
        H2 Z2 buses.
    costs : pd.DataFrame
        Technology cost assumptions.
    nodes : pd.DataFrame
        Pandas DataFrame of locations/nodes to add DRES components for.


    Returns
    -------
    None
        The function modifies the network object in-place by adding components.
    """

    logger.info("Adding Z2 DRES electricity buses and electrolyzers.")
    n.add(
        "Bus",
        nodes.index + " DRES",
        location=nodes.index,
        country=nodes.country.values,
        carrier="AC_DRES",
        unit="MWh_el",
    )
    links = spatial.h2_tyndp.df.loc[buses_h2_z2, ["country"]].join(
        pd.Series(nodes.index, nodes.country, name="node"), on="country"
    )
    n.add(
        "Link",
        (links.node + " DRES Electrolysis " + links.index).values,
        bus0=(links.node + " DRES").values,
        bus1=links.index,
        p_nom_extendable=True,
        carrier="H2 Electrolysis",
        efficiency=costs.at["electrolysis", "efficiency"],
        capital_cost=costs.at["electrolysis", "capital_cost"],
        lifetime=costs.at["electrolysis", "lifetime"],
        marginal_cost=costs.at["electrolysis", "marginal_cost"]
        * costs.at["electrolysis", "efficiency"],
    )


def add_h2_sres_tyndp(
    n: pypsa.Network,
    spatial: SimpleNamespace,
    nodes: pd.DataFrame,
    costs: pd.DataFrame,
) -> None:
    """
    Adds TYNDP SRES buses, with electrolyzers to H2 Z2 and a unidirectional connection to the e-market node.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    spatial : SimpleNamespace
        Namespace object with spatial nodes for different carriers such as `h2_tyndp`.
    nodes : pd.DataFrame
        Electricity buses of countries with H2 zones.
    costs : pd.DataFrame
        Technology cost assumptions.

    Returns
    -------
    None
        The function modifies the network object in-place by adding components.
    """
    logger.info(
        "Adding SRES electricity buses, electrolyzers and grid connection to the e-market."
    )

    # TODO: improve mapping from e-market buses to h2z2 for countries with multiple `h2z2` nodes
    zone_country_z2 = spatial.h2_tyndp.df.country.reindex(spatial.buses_h2_z2)
    country_to_bus_z2 = pd.Series(zone_country_z2.index, index=zone_country_z2.values)
    country_to_bus_z2 = country_to_bus_z2[~country_to_bus_z2.index.duplicated()]

    n.add(
        "Bus",
        nodes.index + " SRES",
        location=nodes.index,
        country=nodes.country.values,
        carrier="AC_SRES",
        unit="MWh_el",
    )

    n.add(
        "Link",
        nodes.index + " SRES Electrolysis",
        bus0=nodes.index + " SRES",
        bus1=nodes.country.map(country_to_bus_z2).values,
        p_nom_extendable=True,
        carrier="H2 Electrolysis",
        efficiency=costs.at["electrolysis", "efficiency"],
        capital_cost=costs.at["electrolysis", "capital_cost"],
        lifetime=costs.at["electrolysis", "lifetime"],
        marginal_cost=costs.at["electrolysis", "marginal_cost"]
        * costs.at["electrolysis", "efficiency"],
    )

    n.add(
        "Link",
        nodes.index + " SRES grid connection",
        bus0=nodes.index + " SRES",
        bus1=nodes.index,
        carrier="SRES grid connection",
        p_nom=np.inf,
        p_min_pu=0,
    )


def add_h2_reconversion_tyndp(
    n: pypsa.Network,
    spatial: SimpleNamespace,
    nodes: pd.Index,
    buses_h2: pd.Index,
    costs: pd.DataFrame,
    options: dict | None = None,
    pemmdb_capacities: pd.DataFrame | None = None,
) -> None:
    """
    Adds TYNDP H2 reconversion with options for Fuel cells, H2 turbines and methanation.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    spatial : SimpleNamespace
        Namespace object with spatial nodes for different carriers such as `h2_tyndp`.
    nodes : pd.Index
        Pandas Index of electricity node locations/nodes.
    buses_h2 : pd.Index
        Pandas Index of hydrogen nodes to which H2 reconversion technologies will connect.
    costs : pd.DataFrame
        Technology cost assumptions.
    options : dict or None, optional
        Dictionary of configuration options. Defaults to empty dict if not provided.
        Key options include:
        - methanation : bool
        - min_part_load_methanation : float
        - hydrogen_fuel_cell : bool
        - hydrogen_turbine : bool
    pemmdb_capacities : pd.DataFrame or None, optional
        PEMMDB capacities. If provided and hydrogen_turbine enabled, Other Non-RES hydrogen turbine price bands are added.

    Returns
    -------
    None
        The function modifies the network object in-place by adding components.
    """

    zone_country = spatial.h2_tyndp.df.country.reindex(buses_h2)
    country_to_bus = pd.Series(zone_country.index, index=zone_country.values)
    country_to_bus = country_to_bus[~country_to_bus.index.duplicated()]

    if options["methanation"]:
        # TODO: this does currently only work for no gas spatial and no co2 spatial
        n.add(
            "Link",
            buses_h2,
            suffix=" Sabatier",
            bus0=buses_h2,
            bus1=spatial.gas.nodes,
            bus2=spatial.co2.nodes,
            p_nom_extendable=True,
            carrier="Sabatier",
            p_min_pu=options["min_part_load_methanation"],
            efficiency=costs.at["methanation", "efficiency"],
            efficiency2=-costs.at["methanation", "efficiency"]
            * costs.at["gas", "CO2 intensity"],
            capital_cost=costs.at["methanation", "capital_cost"]
            * costs.at["methanation", "efficiency"],  # costs given per kW_gas
            lifetime=costs.at["methanation", "lifetime"],
        )

    if options["hydrogen_fuel_cell"]:
        n.add(
            "Link",
            nodes.index + " H2 Z2 h2-fuel-cell",
            bus0=nodes.country.map(country_to_bus).values,
            bus1=nodes.index,
            p_nom_extendable=False,
            carrier="h2-fuel-cell",
            efficiency=costs.at["fuel cell", "efficiency"],
            capital_cost=costs.at["fuel cell", "capital_cost"]
            * costs.at["fuel cell", "efficiency"],  # NB: fixed cost is per MWel
            lifetime=costs.at["fuel cell", "lifetime"],
        )

    if options["hydrogen_turbine"]:
        logger.info(
            "Adding hydrogen CCGT and OCGT turbines for re-electrification. Assuming CCGT and OCGT technology costs."
        )
        add_other_non_res_h2 = (
            pemmdb_capacities is not None
            and pemmdb_capacities.index_carrier.str.startswith(
                "other-non-res-h2", na=False
            ).any()
        )
        if add_other_non_res_h2:
            fuel_carrier = "other-non-res-h2-fuel"
            fuel_bus = f"EU {fuel_carrier}"
            n.add("Carrier", fuel_carrier)
            n.add("Bus", fuel_bus, location="EU", carrier=fuel_carrier, unit="MWh_LHV")
            n.add(
                "Generator",
                fuel_bus,
                bus=fuel_bus,
                carrier=fuel_carrier,
                p_nom_extendable=True,
            )
        for tech, cost_tech in {"h2-ccgt": "CCGT", "h2-ocgt": "OCGT"}.items():
            n.add(
                "Link",
                nodes.index + f" H2 Z2 {tech}",
                bus0=nodes.country.map(country_to_bus).values,
                bus1=nodes.index,
                p_nom_extendable=False,
                carrier=tech,
                efficiency=costs.at[tech, "efficiency"],
                capital_cost=costs.at[cost_tech, "capital_cost"]
                * costs.at[
                    tech, "efficiency"
                ],  # NB: using default assumptions for capex, fixed cost is per MWel
                marginal_cost=costs.at[tech, "VOM"],
                lifetime=costs.at[tech, "lifetime"],
            )
            if add_other_non_res_h2:
                _add_other_non_res_tyndp(
                    n=n,
                    generator=f"other-non-res-{tech}",
                    carrier=tech,
                    carrier_nodes=[fuel_bus],
                    spatial=spatial,
                    costs=costs,
                    pemmdb_capacities=pemmdb_capacities,
                    cost_factors={},
                )


def add_h2_grid_tyndp(
    n: pypsa.Network,
    h2_pipes_file: str,
    costs: pd.DataFrame,
) -> None:
    """
    Adds TYNDP hydrogen pipelines.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    h2_pipes_file : str
        Path to CSV file containing prepped H2 reference grid data.
    costs : pd.DataFrame
        Technology cost assumptions.

    Returns
    -------
    None
        The function modifies the network object in-place by adding components.
    """

    h2_pipes = create_h2_topology_tyndp(n=n, fn_h2_network=h2_pipes_file)

    logger.info("Adding TYNDP H2 reference grid pipelines.")
    n.add(
        "Link",
        h2_pipes.index,
        bus0=h2_pipes.bus0,
        bus1=h2_pipes.bus1,
        p_nom_extendable=False,
        p_nom=h2_pipes.p_nom,
        length=h2_pipes.length,
        bidirectional=False,
        capital_cost=costs.at["H2 (g) pipeline", "capital_cost"]
        * h2_pipes.length.values,
        carrier="H2 pipeline",
        lifetime=costs.at["H2 (g) pipeline", "lifetime"],
    )


def _add_h2_stores_and_links_tyndp(
    n: pypsa.Network,
    storage_tech: str,
    storages: pd.DataFrame,
    costs: pd.DataFrame,
    extendable: bool,
) -> None:
    """
    Adds storage Bus, Store and Charge/Discharge Link components for a given TYNDP H2 storage technology.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    storage_tech: str
        Storage technology cost/carrier key. Can be either 'cavern-storage' or
        'tank-storage'.
    storages : pd.DataFrame
        Prepped TYNDP H2 storage assets of this technology. The `bus` column holds the
        storage bus names (e.g. "DEh2 Storage_Daily"), matching the TYNDP market-output
        asset naming convention, and `location` the H2 bus to connect to.
    costs : pd.DataFrame
        Technology cost assumptions.
    extendable : bool
        Whether the added storage components shall be extendable in the optimization or not.

    Returns
    -------
    None
        The function modifies the network object in-place by adding components.
    """
    bus_names = pd.Index(storages.bus)
    buses = storages.location.values

    n.add(
        "Bus",
        bus_names,
        location=buses,
        carrier=f"H2 {storage_tech}",
        x=n.buses.loc[buses].x.values,
        y=n.buses.loc[buses].y.values,
    )

    n.add(
        "Store",
        bus_names,
        bus=bus_names,
        e_nom_extendable=extendable,
        e_cyclic=True,
        carrier=f"H2 {storage_tech}",
        capital_cost=costs.at[storage_tech, "capital_cost"],
        lifetime=costs.at[storage_tech, "lifetime"],
    )

    n.add(
        "Link",
        bus_names,
        suffix=" charger",
        bus0=buses,
        bus1=bus_names,
        carrier=f"H2 {storage_tech} charger",
        efficiency=storages.efficiency_charge.values,
        marginal_cost=costs.at[storage_tech, "marginal_cost"],
        p_nom_extendable=extendable,
        lifetime=costs.at[storage_tech, "lifetime"],
    )

    n.add(
        "Link",
        bus_names,
        suffix=" discharger",
        bus0=bus_names,
        bus1=buses,
        carrier=f"H2 {storage_tech} discharger",
        efficiency=storages.efficiency_discharge.values,
        marginal_cost=costs.at[storage_tech, "marginal_cost"],
        p_nom_extendable=extendable,
        lifetime=costs.at[storage_tech, "lifetime"],
    )


def add_h2_storage_tyndp(
    n: pypsa.Network,
    buses_h2: pd.Index,
    h2_storages_fn: str,
    costs: pd.DataFrame,
    tyndp_stores: list[str],
) -> None:
    """
    Adds TYNDP daily (tank) and monthly (cavern) H2 storage from the prepped TYNDP H2 storage data.

    Storages are added as non-extendable components for each asset listed in the TYNDP
    data, with the TYNDP charge and discharge efficiencies. `_add_h2_storage_capacities`
    later fills in their capacities.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    buses_h2 : pd.Index
        Nodes of H2 buses the storages may connect to.
    h2_storages_fn : str
        Path to CSV file containing prepped TYNDP H2 storage assets.
    costs : pd.DataFrame
        Technology cost assumptions.
    tyndp_stores : list[str]
        TYNDP storage technologies to add. H2 tanks are added for `H2 tank-storage` and caverns for `H2 cavern-storage`.

    Returns
    -------
    None
        The function modifies the network object in-place by adding components.
    """
    h2_storages = pd.read_csv(h2_storages_fn)
    if not (
        invalid := h2_storages.location[~h2_storages.location.isin(buses_h2)]
    ).empty:
        raise ValueError(
            f"TYNDP H2 storage assets at unknown H2 buses: {invalid.tolist()}"
        )

    if "H2 tank-storage" in tyndp_stores:
        logger.info("Adding TYNDP H2 daily (tank) storage.")
        _add_h2_stores_and_links_tyndp(
            n=n,
            storage_tech="tank-storage",
            storages=h2_storages.query("flexibility == 'Daily'"),
            costs=costs,
            extendable=False,
        )

    if "H2 cavern-storage" in tyndp_stores:
        logger.info("Adding TYNDP H2 monthly (cavern) storage.")
        _add_h2_stores_and_links_tyndp(
            n=n,
            storage_tech="cavern-storage",
            storages=h2_storages.query("flexibility == 'Monthly'"),
            costs=costs,
            extendable=False,
        )


def add_h2_topology_tyndp(
    n: pypsa.Network,
    pop_layout: pd.DataFrame,
    spatial: SimpleNamespace,
    h2_pipes_file: str,
    costs: pd.DataFrame,
    options: dict,
    h2_demand_z1_file: str,
    h2_demand_z2_file: str,
    smr_fn: str,
    h2_storages_fn: str,
    p2g_shares_fn: str,
    tyndp_stores: list[str],
    pemmdb_capacities: pd.DataFrame | None = None,
) -> None:
    """
    Add TYNDP H2 topology to the network.
    This adds new single country H2 buses (Z1 + Z2 nodes) and pipeline connections
    between the different countries.

    Additionally added:
        * H2 production (Z1: SMR (optional), ATR (optional); Z2: SMR CC (optional), Electrolysis)
        * H2 DRES & SRES electricity nodes and Electrolysis to Z2
        * H2 Z1 and Z2 demand
        * H2 reconversion (Fuel cells (optional), H2 turbines (optional), methanation (optional))
        * H2 grid (H2 reference grid)
        * H2 storage in Z2 (H2 tanks (daily); Salt caverns (monthly))

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    pop_layout : pd.DataFrame
        Population layout with index of locations/nodes.
    spatial : SimpleNamespace
        Namespace object with spatial nodes for different carriers such as `h2_tyndp`.
    h2_pipes_file : str
        Path to CSV file containing prepped H2 reference grid data.
    costs : pd.DataFrame
        Technology cost assumptions.
    options : dict, optional
       Dictionary of configuration options. Defaults to empty dict if not provided.
    h2_demand_z1_file : str
        Path to CSV file containing exogenous Z1 hydrogen demand time series.
    h2_demand_z2_file : str
        Path to CSV file containing exogenous Z2 hydrogen demand time series.
    smr_fn : str
        Path to CSV file containing prepped TYNDP SMR and SMR CC assets.
    h2_storages_fn : str
        Path to CSV file containing prepped TYNDP H2 storage assets.
    p2g_shares_fn : str
        Path to CSV file containing P2G shares for each electrolyser link.
    tyndp_stores : list[str]
        TYNDP storage technologies to add (`H2 tank-storage`, `H2 cavern-storage`).
    pemmdb_capacities : pd.DataFrame or None, optional
        PEMMDB capacities including the Other Non-RES hydrogen price bands.

    Returns
    -------
    None
        The function modifies the network object in-place by adding components.
    """

    logger.info(
        "Adding TYNDP hydrogen topology and techs: carrier, Z1 and Z2 buses, production, reconversion (optional), grid, storage."
    )

    # add H2 as carrier
    n.add("Carrier", "H2")

    electricity_nodes = n.buses.index.intersection(pop_layout.index)
    missing_nodes = pop_layout.index.difference(n.buses.index)
    if not missing_nodes.empty:
        logger.warning(
            f"Dropping TYNDP nodes not present in the network (no reference-grid "
            f"connections): {', '.join(sorted(missing_nodes))}"
        )

    h2_zone_countries = spatial.h2_tyndp.df.country[  # noqa: F841
        spatial.h2_tyndp.df.category.isin(["Z1", "Z2"])
    ].unique()
    nodes = n.buses.loc[electricity_nodes, :].query("country in @h2_zone_countries")
    dres_nodes = n.buses.query("carrier == 'AC' and country in @h2_zone_countries")

    # add H2 Buses
    logger.info("Adding TYNDP H2 nodes.")

    n.add(
        "Bus",
        spatial.h2_tyndp.nodes,
        x=spatial.h2_tyndp.x,
        y=spatial.h2_tyndp.y,
        location=spatial.h2_tyndp.locations,
        country=spatial.h2_tyndp.country,
        category=spatial.h2_tyndp.category,
        carrier="H2",
        unit="MWh_LHV",
    )

    # define H2 topology
    buses_h2_z1 = spatial.buses_h2_z1
    buses_h2_z2 = spatial.buses_h2_z2

    # countries without a dedicated Z1 bus use their Z2 bus for Z1-role production
    country_z1 = pd.Series(
        buses_h2_z1, index=spatial.h2_tyndp.df.loc[buses_h2_z1].country.values
    )
    country_z2 = pd.Series(
        buses_h2_z2, index=spatial.h2_tyndp.df.loc[buses_h2_z2].country.values
    )
    country_z2 = country_z2[~country_z2.index.duplicated()]
    buses_h2_z1_effective = pd.Index(country_z1.combine_first(country_z2))

    # add H2 production (Z1: SMR (optional), ATR (optional); Z2: SMR CC (optional), Electrolysis)
    add_h2_production_tyndp(
        n=n,
        nodes=nodes,
        buses_h2=buses_h2_z1_effective,
        costs=costs,
        spatial=spatial,
        smr_fn=smr_fn,
        p2g_shares_fn=p2g_shares_fn,
        options=options,
    )

    # add H2 DRES electricity nodes and Electrolysis to Z2
    add_h2_dres_tyndp(
        n=n, spatial=spatial, buses_h2_z2=buses_h2_z2, nodes=dres_nodes, costs=costs
    )

    # add H2 SRES electricity nodes, Electrolysis to H2 Z2 and grid connection
    add_h2_sres_tyndp(n=n, nodes=nodes, spatial=spatial, costs=costs)

    # add H2 reconversion (Fuel cells (optional), H2 turbines (optional), methanation (optional))
    add_h2_reconversion_tyndp(
        n=n,
        spatial=spatial,
        nodes=nodes,
        buses_h2=buses_h2_z2,
        costs=costs,
        options=options,
        pemmdb_capacities=pemmdb_capacities,
    )

    # add H2 grid (H2 reference grid)
    add_h2_grid_tyndp(
        n=n,
        h2_pipes_file=h2_pipes_file,
        costs=costs,
    )

    # add H2 storage (daily tank and monthly cavern storage)
    add_h2_storage_tyndp(
        n=n,
        buses_h2=spatial.h2_tyndp.nodes,
        h2_storages_fn=h2_storages_fn,
        costs=costs,
        tyndp_stores=tyndp_stores,
    )

    # add exogenous hydrogen demand
    add_h2_demand_tyndp(
        n=n, h2_demand_z1_file=h2_demand_z1_file, h2_demand_z2_file=h2_demand_z2_file
    )


def add_h2_demand_tyndp(
    n: pypsa.Network, h2_demand_z1_file: str, h2_demand_z2_file: str
) -> None:
    """
    Add exogenous TYNDP hydrogen demand to the network.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    h2_demand_z1_file : str
        Path to CSV file containing exogenous Z1 hydrogen demand time series.
    h2_demand_z2_file : str
        Path to CSV file containing exogenous Z2 hydrogen demand time series.
    """
    logger.info("Add exogenous hydrogen demand to network")

    demand = pd.concat(
        [
            pd.read_csv(h2_demand_z1_file, index_col=0, parse_dates=True),
            pd.read_csv(h2_demand_z2_file, index_col=0, parse_dates=True),
        ],
        axis=1,
    ).reindex(n.snapshots)

    # check for missing buses
    h2_buses = n.buses[n.buses.carrier == "H2"].index
    if not demand.columns.difference(h2_buses).empty:
        missing = demand.columns.difference(h2_buses)
        logger.warning(
            f"The following H2 demand buses are not in the network and are dropped {missing}"
        )
        demand.drop(missing, inplace=True, axis=1)

    # add exogenous demand
    n.add(
        "Load",
        demand.columns,
        suffix=" exogenous demand",
        bus=demand.columns,
        carrier="H2 exogenous demand",
        p_set=demand,
    )


def add_synfuels_tyndp(
    n: pypsa.Network,
    costs: pd.DataFrame,
    demand: pd.DataFrame,
    generators: pd.DataFrame,
    carriers: dict[str, str],
    spatial: SimpleNamespace,
    nyears: float,
    beccs_scope: float,
) -> None:
    """
    Add TYNDP synthetic fuel production and supply to the oil and gas buses.

    Each synthetic fuel with a demand gets an EU bus (MWh_H2), production
    links from every H2 Zone 2 node and a conversion link that supplies the
    demand to the substituted fossil carrier bus. The biogenic CO2 (BECCS)
    potential limits the CO2 used by synthetic fuel production and the CO2
    stored by biogenic carbon capture.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    costs : pd.DataFrame
        Technology cost assumptions.
    demand : pd.DataFrame
        Synthetic fuel demand time series (MW_H2).
    generators : pd.DataFrame
        Synthetic fuel generator properties, including the biogenic CO2 potential (t_CO2).
    carriers : dict[str, str]
        Fossil carrier substituted by each synthetic fuel.
    spatial : SimpleNamespace
        Spatial resolution information.
    nyears : float
        Fraction of the year covered by the snapshots, used to scale the CO2 limit.
    beccs_scope : float
        Ratio of the model scope to EU27 for the biogenic CO2 capture limit.
    """
    logger.info("Adding TYNDP synthetic fuels.")

    # TODO: this does currently only work for no oil, gas and co2 spatial
    demand = demand.loc[:, demand.sum() > 0]
    synfuels = demand.columns
    fossils = pd.Series(carriers).loc[synfuels]
    conversion = synfuels + " to " + fossils.values
    fossil_buses = fossils.map(
        {"oil": spatial.oil.nodes[0], "gas": spatial.gas.nodes[0]}
    )

    n.add("Bus", "EU " + synfuels, location="EU", carrier=synfuels, unit="MWh_H2")

    for fuel in synfuels:
        n.add(
            "Link",
            spatial.buses_h2_z2,
            suffix=f" H2 to {fuel}",
            bus0=spatial.buses_h2_z2,
            bus1=f"EU {fuel}",
            bus2=spatial.co2.nodes,
            carrier=f"H2 to {fuel}",
            efficiency=1.0,
            efficiency2=-costs.at[f"H2 to {fuel}", "carbondioxide-input"],
            p_nom_extendable=False,
        )

    p_set = demand.set_axis(conversion, axis=1)
    p_nom = p_set.max()
    n.add(
        "Link",
        conversion,
        bus0="EU " + synfuels,
        bus1=fossil_buses.values,
        carrier=conversion,
        efficiency=costs.loc[conversion, "efficiency"].values,
        p_nom=p_nom.values,
        p_min_pu=p_set / p_nom,
        p_max_pu=p_set / p_nom,
    )

    n.add(
        "GlobalConstraint",
        "co2_synfuels_limit",
        type="co2_synfuels",
        sense="<=",
        constant=generators.at["CO2-Synfuels", "e_sum_max"] * nyears,
    )

    n.add(
        "GlobalConstraint",
        "co2_biogenic_capture_limit",
        type="co2_biogenic_capture",
        sense="<=",
        constant=generators.at["CO2-Synfuels", "e_sum_max"] * nyears * beccs_scope,
    )


def add_synfuel_domestic_share(n: pypsa.Network, shares: dict[str, float]) -> None:
    """
    Add floors on the domestic production share of TYNDP synthetic fuels.

    Each share is stored as a ``synfuel_domestic_share`` global constraint
    and enforced in ``solve_network``.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    shares : dict[str, float]
        Domestic share of each floored synthetic fuel in the current planning
        horizon.
    """
    # TODO: apply the share per country once e-liquids are spatially resolved
    fuels = pd.Index(list(shares))
    n.add(
        "GlobalConstraint",
        "synfuel_domestic_share " + fuels,
        type="synfuel_domestic_share",
        sense=">=",
        constant=list(shares.values()),
        carrier_attribute=fuels,
    )


def add_h2_production(n, nodes, options, spatial, costs):
    """
    Adds base H2 production technologies.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    nodes : pd.Index
        Pandas Index of locations/nodes.
    options : dict, optional
        Dictionary of configuration options. Defaults to empty dict if not provided.
        Key options include:
        - SMR_cc : bool
        - SMR : bool
        - cc_fraction : float
    spatial : object, optional
        Object containing spatial information about nodes and their locations.
    costs : pd.DataFrame
        Technology cost assumptions.

    Returns
    -------
    None
        The function modifies the network object in-place by adding components.
    """

    # add H2 production technologies
    n.add(
        "Link",
        nodes + " H2 Electrolysis",
        bus1=nodes + " H2",
        bus0=nodes,
        p_nom_extendable=True,
        carrier="H2 Electrolysis",
        efficiency=costs.at["electrolysis", "efficiency"],
        capital_cost=costs.at["electrolysis", "capital_cost"],
        p_min_pu=options["min_part_load_electrolysis"],
        lifetime=costs.at["electrolysis", "lifetime"],
    )

    if options["SMR_cc"]:
        logger.info("Adding SMR CC.")
        n.add(
            "Link",
            spatial.nodes,
            suffix=" SMR CC",
            bus0=spatial.gas.nodes,
            bus1=nodes + " H2",
            bus2="co2 atmosphere",
            bus3=spatial.co2.nodes,
            p_nom_extendable=True,
            carrier="SMR CC",
            efficiency=costs.at["SMR CC", "efficiency"],
            efficiency2=costs.at["gas", "CO2 intensity"] * (1 - options["cc_fraction"]),
            efficiency3=costs.at["gas", "CO2 intensity"] * options["cc_fraction"],
            capital_cost=costs.at["SMR CC", "capital_cost"],
            lifetime=costs.at["SMR CC", "lifetime"],
        )

    if options["SMR"]:
        logger.info("Adding SMR.")
        n.add(
            "Link",
            nodes + " SMR",
            bus0=spatial.gas.nodes,
            bus1=nodes + " H2",
            bus2="co2 atmosphere",
            p_nom_extendable=True,
            carrier="SMR",
            efficiency=costs.at["SMR", "efficiency"],
            efficiency2=costs.at["gas", "CO2 intensity"],
            capital_cost=costs.at["SMR", "capital_cost"],
            lifetime=costs.at["SMR", "lifetime"],
        )


def add_h2_reconversion(n, nodes, options, spatial, costs):
    """
    Adds base H2 reconversion technologies (optional).

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    nodes : pd.Index
        Pandas Index of locations/nodes.
    options : dict, optional
        Dictionary of configuration options. Defaults to empty dict if not provided.
        Key options include:
        - hydrogen_fuel_cell : bool
        - hydrogen_turbine : bool
        - methanation : bool
    spatial : object, optional
        Object containing spatial information about nodes and their locations.
    costs : pd.DataFrame
        Technology cost assumptions.

    Returns
    -------
    None
        The function modifies the network object in-place by adding H2 components.
    """

    if options["methanation"]:
        logger.info("Adding Sabatier methanation.")
        n.add(
            "Link",
            spatial.nodes,
            suffix=" Sabatier",
            bus0=nodes + " H2",
            bus1=spatial.gas.nodes,
            bus2=spatial.co2.nodes,
            p_nom_extendable=True,
            carrier="Sabatier",
            p_min_pu=options["min_part_load_methanation"],
            efficiency=costs.at["methanation", "efficiency"],
            efficiency2=-costs.at["methanation", "efficiency"]
            * costs.at["gas", "CO2 intensity"],
            capital_cost=costs.at["methanation", "capital_cost"]
            * costs.at["methanation", "efficiency"],  # costs given per kW_gas
            lifetime=costs.at["methanation", "lifetime"],
        )

    if options["hydrogen_fuel_cell"]:
        logger.info("Adding hydrogen fuel cell for re-electrification.")
        n.add(
            "Link",
            nodes + " H2 Fuel Cell",
            bus0=nodes + " H2",
            bus1=nodes,
            p_nom_extendable=True,
            carrier="H2 Fuel Cell",
            efficiency=costs.at["fuel cell", "efficiency"],
            capital_cost=costs.at["fuel cell", "capital_cost"]
            * costs.at["fuel cell", "efficiency"],  # NB: fixed cost is per MWel
            lifetime=costs.at["fuel cell", "lifetime"],
        )

    if options["hydrogen_turbine"]:
        logger.info(
            "Adding hydrogen turbine for re-electrification. Assuming OCGT technology costs."
        )
        # TODO: perhaps replace with hydrogen-specific technology assumptions.
        n.add(
            "Link",
            nodes + " H2 turbine",
            bus0=nodes + " H2",
            bus1=nodes,
            p_nom_extendable=True,
            carrier="H2 turbine",
            efficiency=costs.at["OCGT", "efficiency"],
            capital_cost=costs.at["OCGT", "capital_cost"]
            * costs.at["OCGT", "efficiency"],  # NB: fixed cost is per MWel
            marginal_cost=costs.at["OCGT", "VOM"],
            lifetime=costs.at["OCGT", "lifetime"],
        )


def add_h2_storage(n, nodes, options, cavern_types, h2_cavern_file, costs):
    """
    Adds H2 storage as underground cavern storage (optional) and H2 steel tanks.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    nodes : pd.Index
        Pandas Index of locations/nodes.
    options : dict, optional
        Dictionary of configuration options. Defaults to empty dict if not provided.
        Key options include:
        - hydrogen_underground_storage : bool
    cavern_types : list
        List of underground storage types to consider.
    h2_cavern_file : str
        Path to CSV file containing hydrogen cavern storage potentials.
    costs : pd.DataFrame
        Technology cost assumptions.

    Returns
    -------
    None
        The function modifies the network object in-place by adding H2 components.
    """

    logger.info("Adding hydrogen storage.")

    h2_caverns = (
        pd.read_csv(h2_cavern_file, index_col=0)
        if options["hydrogen_underground_storage"]
        else pd.DataFrame()
    )

    if not h2_caverns.empty and set(cavern_types).intersection(h2_caverns.columns):
        h2_caverns = h2_caverns[cavern_types].sum(axis=1)

        # only use sites with at least 2 TWh potential
        h2_caverns = h2_caverns[h2_caverns > 2]

        # convert TWh to MWh
        h2_caverns = h2_caverns * 1e6

        # clip at 1000 TWh for one location
        h2_caverns.clip(upper=1e9, inplace=True)

        logger.info("Add hydrogen underground storage")

        h2_capital_cost = costs.at["hydrogen storage underground", "capital_cost"]

        n.add(
            "Store",
            h2_caverns.index + " H2 Store",
            bus=h2_caverns.index + " H2",
            e_nom_extendable=True,
            e_nom_max=h2_caverns.values,
            e_cyclic=True,
            carrier="H2 Store",
            capital_cost=h2_capital_cost,
            lifetime=costs.at["hydrogen storage underground", "lifetime"],
        )

    # hydrogen stored overground (where not already underground)
    tech = "hydrogen storage tank type 1 including compressor"
    nodes_overground = h2_caverns.index.symmetric_difference(nodes)

    n.add(
        "Store",
        nodes_overground + " H2 Store",
        bus=nodes_overground + " H2",
        e_nom_extendable=True,
        e_cyclic=True,
        carrier="H2 Store",
        capital_cost=costs.at[tech, "capital_cost"],
        lifetime=costs.at[tech, "lifetime"],
    )


def add_gas_network(n, spatial, gas_pipes, options, costs, gas_input_nodes):
    """
    Adds natural gas infrastructure, incl. LNG terminals, production, storage and entry-points.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    spatial : SimpleNamespace
        Object containing spatial information about nodes and their locations.
    gas_pipes : pd.DataFrame
        Dataframe containing gas network data.
    options : dict, optional
        Dictionary of configuration options. Defaults to empty dict if not provided.
        Key options include:
        - H2_retrofit : bool
        - gas_network_connectivity_upgrade : int
    costs : pd.DataFrame
        Technology cost assumptions.
    gas_input_nodes : pd.DataFrame, optional
       DataFrame containing gas input node information (LNG, pipeline, etc.)

    Returns
    -------
    None
        The function modifies the network object in-place by adding gas grid components.
    """

    logger.info(
        "Adding natural gas infrastructure, incl. LNG terminals, production, storage and entry-points."
    )

    add_carrier_buses(
        n=n,
        carrier="gas",
        costs=costs,
        spatial=spatial,
        options=options,
        cf_industry=None,
    )

    if options["H2_retrofit"]:
        gas_pipes["p_nom_max"] = gas_pipes.p_nom
        gas_pipes["p_nom_min"] = 0.0
        # 0.1 EUR/MWkm/a to prefer decommissioning to address degeneracy
        gas_pipes["capital_cost"] = 0.1 * gas_pipes.length
        gas_pipes["p_nom_extendable"] = True
    else:
        gas_pipes["p_nom_max"] = np.inf
        gas_pipes["p_nom_min"] = gas_pipes.p_nom
        gas_pipes["capital_cost"] = (
            gas_pipes.length * costs.at["CH4 (g) pipeline", "capital_cost"]
        )
        gas_pipes["p_nom_extendable"] = False

    n.add(
        "Link",
        gas_pipes.index,
        bus0=gas_pipes.bus0 + " gas",
        bus1=gas_pipes.bus1 + " gas",
        p_min_pu=gas_pipes.p_min_pu,
        p_nom=gas_pipes.p_nom,
        p_nom_extendable=gas_pipes.p_nom_extendable,
        p_nom_max=gas_pipes.p_nom_max,
        p_nom_min=gas_pipes.p_nom_min,
        length=gas_pipes.length,
        capital_cost=gas_pipes.capital_cost,
        tags=gas_pipes.name,
        carrier="gas pipeline",
        lifetime=np.inf,
    )

    # remove fossil generators where there is neither
    # production, LNG terminal, nor entry-point beyond system scope

    unique = gas_input_nodes.index.unique()
    gas_i = n.generators.carrier == "gas"
    internal_i = ~n.generators.bus.map(n.buses.location).isin(unique)

    remove_i = n.generators[gas_i & internal_i].index
    n.generators.drop(remove_i, inplace=True)

    input_types = ["lng", "pipeline", "production"]
    p_nom = gas_input_nodes[input_types].sum(axis=1).rename(lambda x: x + " gas")
    n.generators.loc[gas_i, "p_nom_extendable"] = False
    n.generators.loc[gas_i, "p_nom"] = p_nom

    # add existing gas storage capacity
    gas_i = n.stores.carrier == "gas"
    e_nom = (
        gas_input_nodes["storage"]
        .rename(lambda x: x + " gas Store")
        .reindex(n.stores.index)
        .fillna(0.0)
        * 1e3
    )  # MWh_LHV
    e_nom.clip(
        upper=e_nom.quantile(0.98), inplace=True
    )  # limit extremely large storage
    n.stores.loc[gas_i, "e_nom_min"] = e_nom

    # add candidates for new gas pipelines to achieve full connectivity

    G = nx.Graph()

    gas_buses = n.buses.loc[n.buses.carrier == "gas", "location"]
    G.add_nodes_from(np.unique(gas_buses.values))

    sel = gas_pipes.p_nom > 1500
    attrs = ["bus0", "bus1", "length"]
    G.add_weighted_edges_from(gas_pipes.loc[sel, attrs].values)

    # find all complement edges
    complement_edges = pd.DataFrame(complement(G).edges, columns=["bus0", "bus1"])

    # check if network is already fully connected and only add new pipelines if not
    if len(complement_edges) > 0:
        complement_edges["length"] = complement_edges.apply(
            haversine, axis=1, args=(n,)
        )

        # apply k_edge_augmentation weighted by length of complement edges
        k_edge = options["gas_network_connectivity_upgrade"]
        if augmentation := list(
            k_edge_augmentation(G, k_edge, avail=complement_edges.values)
        ):
            new_gas_pipes = pd.DataFrame(augmentation, columns=["bus0", "bus1"])
            new_gas_pipes["length"] = new_gas_pipes.apply(haversine, axis=1, args=(n,))

            new_gas_pipes.index = new_gas_pipes.apply(
                lambda x: f"gas pipeline new {x.bus0} <-> {x.bus1}", axis=1
            )

            n.add(
                "Link",
                new_gas_pipes.index,
                bus0=new_gas_pipes.bus0 + " gas",
                bus1=new_gas_pipes.bus1 + " gas",
                p_min_pu=-1,  # new gas pipes are bidirectional
                p_nom_extendable=True,
                length=new_gas_pipes.length,
                capital_cost=new_gas_pipes.length
                * costs.at["CH4 (g) pipeline", "capital_cost"],
                carrier="gas pipeline new",
                lifetime=costs.at["CH4 (g) pipeline", "lifetime"],
            )


def add_h2_pipeline_retrofit(n, gas_pipes, options, costs):
    """
    Adds retrofitting options of existing CH4 pipes to H2 pipes.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    gas_pipes : pd.DataFrame
        Dataframe containing gas network data.
    options : dict, optional
        Dictionary of configuration options. Defaults to empty dict if not provided.
        Key options include:
        - H2_retrofit_capacity_per_CH4 : float
    costs : pd.DataFrame
        Technology cost assumptions.

    Returns
    -------
    None
        The function modifies the network object in-place by adding H2 retrofitting components.
    """

    logger.info("Adding retrofitting options of existing CH4 pipes to H2 pipes.")

    fr = "gas pipeline"
    to = "H2 pipeline retrofitted"
    h2_pipes = gas_pipes.rename(index=lambda x: x.replace(fr, to))

    n.add(
        "Link",
        h2_pipes.index,
        bus0=h2_pipes.bus0 + " H2",
        bus1=h2_pipes.bus1 + " H2",
        p_min_pu=-1.0,  # allow that all H2 retrofit pipelines can be used in both directions
        p_nom_max=h2_pipes.p_nom * options["H2_retrofit_capacity_per_CH4"],
        p_nom_extendable=True,
        length=h2_pipes.length,
        capital_cost=costs.at["H2 (g) pipeline repurposed", "capital_cost"]
        * h2_pipes.length,
        tags=h2_pipes.name,
        carrier="H2 pipeline retrofitted",
        lifetime=costs.at["H2 (g) pipeline repurposed", "lifetime"],
    )


def add_h2_pipeline_new(n, costs):
    """
    Adds options for new H2 pipelines.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    costs : pd.DataFrame
        Technology cost assumptions.

    Returns
    -------
    None
        The function modifies the network object in-place by adding new H2 pipeline components.
    """

    logger.info("Add options for new hydrogen pipelines.")

    h2_pipes = create_network_topology(
        n, "H2 pipeline ", carriers=["DC", "gas pipeline"]
    )

    # TODO Add efficiency losses
    n.add(
        "Link",
        h2_pipes.index,
        bus0=h2_pipes.bus0.values + " H2",
        bus1=h2_pipes.bus1.values + " H2",
        p_min_pu=-1,
        p_nom_extendable=True,
        length=h2_pipes.length.values,
        capital_cost=costs.at["H2 (g) pipeline", "capital_cost"]
        * h2_pipes.length.values,
        carrier="H2 pipeline",
        lifetime=costs.at["H2 (g) pipeline", "lifetime"],
    )


def add_h2_gas_infrastructure(
    n,
    costs,
    pop_layout,
    h2_cavern_file,
    h2_pipes_file,
    cavern_types,
    clustered_gas_network_file,
    gas_input_nodes,
    spatial,
    options,
    h2_demand_z1_file,
    h2_demand_z2_file,
    smr_fn,
    p2g_shares_fn,
    h2_storages_fn,
    tyndp_stores,
    pemmdb_capacities=None,
):
    """
    Add hydrogen and gas infrastructure to the network.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    costs : pd.DataFrame
        Cost assumptions for different technologies. Must include gas and hydrogen assumptions.
    pop_layout : pd.DataFrame
        Population layout with index of locations/nodes.
    h2_cavern_file : str
        Path to CSV file containing hydrogen cavern storage potentials.
    h2_pipes_file : str
        Path to CSV file containing prepped H2 reference grid data.
    cavern_types : list
        List of underground storage types to consider.
    clustered_gas_network_file : str, optional
        Path to CSV file containing gas network data.
    gas_input_nodes : pd.DataFrame, optional
        DataFrame containing gas input node information (LNG, pipeline, etc.)
    spatial : object, optional
        Object containing spatial information about nodes and their locations.
    options : dict, optional
        Dictionary of configuration options. Defaults to empty dict if not provided.
        Key options include:
        - hydrogen_fuel_cell : bool
        - hydrogen_turbine : bool
        - hydrogen_underground_storage : bool
        - gas_network : bool
        - H2_retrofit : bool
        - H2_network : bool
        - SMR_cc : bool
        - SMR : bool
        - cc_fraction : float
        - methanation : bool
    h2_demand_z1_file : str
        Path to CSV file containing exogenous Z1 hydrogen demand data.
    h2_demand_z2_file : str
        Path to CSV file containing exogenous Z2 hydrogen demand data.
    smr_fn : str
        Path to CSV file containing prepped TYNDP SMR and SMR CC assets.
    p2g_shares_fn : str
        Path to CSV file containing P2G shares for each electrolyser link.
    h2_storages_fn : str
        Path to CSV file containing prepped TYNDP H2 storage assets.
    tyndp_stores : list[str]
        TYNDP storage technologies to add (`H2 tank-storage`, `H2 cavern-storage`).
    pemmdb_capacities : pd.DataFrame, optional
        PEMMDB capacities including the Other Non-RES hydrogen price bands.

    Returns
    -------
    None
        The function modifies the network object in-place by adding various
        storage and grid components.

    Notes
    -----
    This function adds multiple types of storage and grid infrastructure, some of which needs to be enabled in options:
    - Hydrogen infrastructure (electrolysis, SMR (optional), fuel cells (optional), storage, pipelines (optional))
    - Gas network infrastructure (optional)
    - Carbon capture and conversion facilities (if enabled in options)
    """

    # Set defaults
    options = options or {}

    if options["h2_topology_tyndp"]:
        add_h2_topology_tyndp(
            n=n,
            pop_layout=pop_layout,
            spatial=spatial,
            h2_pipes_file=h2_pipes_file,
            costs=costs,
            options=options,
            h2_demand_z1_file=h2_demand_z1_file,
            h2_demand_z2_file=h2_demand_z2_file,
            smr_fn=smr_fn,
            p2g_shares_fn=p2g_shares_fn,
            h2_storages_fn=h2_storages_fn,
            tyndp_stores=tyndp_stores,
            pemmdb_capacities=pemmdb_capacities,
        )
    else:
        # add base h2 technologies (carrier, production, reconversion, storage)
        logger.info(
            "Adding base H2 components and techs: carrier, production, reconversion (optional), storage."
        )

        nodes = pop_layout.index

        # add H2 carrier and buses
        n.add("Carrier", "H2")
        n.add("Bus", nodes + " H2", location=nodes, carrier="H2", unit="MWh_LHV")

        # add production, reconversion (optional) and storage
        add_h2_production(
            n=n,
            nodes=nodes,
            options=options,
            spatial=spatial,
            costs=costs,
        )
        add_h2_reconversion(
            n=n,
            nodes=nodes,
            options=options,
            spatial=spatial,
            costs=costs,
        )
        add_h2_storage(
            n=n,
            nodes=nodes,
            options=options,
            cavern_types=cavern_types,
            h2_cavern_file=h2_cavern_file,
            costs=costs,
        )

    # add gas network, along with new and retrofitted H2 pipelines
    if options["gas_network"] or options["H2_retrofit"]:
        gas_pipes = pd.read_csv(clustered_gas_network_file, index_col=0)

        if options["gas_network"]:
            add_gas_network(
                n=n,
                spatial=spatial,
                gas_pipes=gas_pipes,
                options=options,
                costs=costs,
                gas_input_nodes=gas_input_nodes,
            )

        if options["H2_retrofit"] and not options["h2_topology_tyndp"]:
            add_h2_pipeline_retrofit(
                n=n,
                gas_pipes=gas_pipes,
                options=options,
                costs=costs,
            )

    if options["H2_network"] and not options["h2_topology_tyndp"]:
        add_h2_pipeline_new(n=n, costs=costs)


def attach_gas_load(
    n: pypsa.Network,
    gas_demand_fn: str,
    options: dict,
    costs: pd.DataFrame,
    spatial: SimpleNamespace,
):
    """
    Attach exogenous gas demand to the network as Load with CO2 emissions tracking.

    Creates 'exogenous gas demand' buses, loads, and links that consume gas from
    main gas buses and emit CO2 to atmosphere based on gas carbon intensity.

    Parameters
    ----------
    n : pypsa.Network
        The network object to add offshore hubs and grid to.
    gas_demand_fn : str
        Exogenous gas demand file name.
    options : dict
        Dictionary of configuration options including:
        - gas_demand_exogenously
    costs : pd.DataFrame
        Technology costs assumptions.
    spatial : SimpleNamespace
        Object containing spatial information about nodes and their locations.
    """

    gas_demand = pd.read_csv(gas_demand_fn, index_col=0) / 8760

    if options["gas_network"]:
        spatial_gas_demand = gas_demand.rename(
            index=lambda x: x + " exogenous gas demand"
        )
    else:
        spatial_gas_demand = gas_demand.sum().rename(
            {"p_nom": "EU exogenous gas demand"}
        )

    n.add(
        "Bus",
        spatial.gas.exo_demand,
        location=spatial.gas.locations,
        carrier="exogenous gas demand",
        unit="MWh_LHV",
    )

    n.add(
        "Load",
        spatial.gas.exo_demand,
        bus=spatial.gas.exo_demand,
        carrier="exogenous gas demand",
        p_set=spatial_gas_demand,
    )

    n.add(
        "Link",
        spatial.gas.exo_demand,
        bus0=spatial.gas.nodes,
        bus1=spatial.gas.exo_demand,
        bus2="co2 atmosphere",
        carrier="exogenous gas demand",
        p_nom=np.inf,
        efficiency=1.0,
        efficiency2=costs.at["gas", "CO2 intensity"],
    )


def add_hybrid_heating_tyndp(
    n: pypsa.Network,
    costs: pd.DataFrame,
    cop_profiles_file: str,
    thermal_demand_files: dict[str, str],
    hybrid_heating_boilers_file: str,
    spatial: SimpleNamespace,
) -> None:
    """
    Add TYNDP hybrid heat pumps with their exogenous heat demand.

    Independent of ``sector.heating``. Per backup fuel (CH4, H2) and node, a
    heat bus with the TYNDP thermal demand is supplied by an air heat pump or
    a CH4 or H2 boiler. Capacities are fixed and infinite, not optimised.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    costs : pd.DataFrame
        Technology costs, providing ``hybrid gas boiler`` and
        ``hybrid H2 boiler`` efficiencies and the gas CO2 intensity.
    cop_profiles_file : str
        Path to the TYNDP COP profiles (`build_tyndp_cop_profiles`).
    thermal_demand_files : dict[str, str]
        Paths to the thermal demand time series in MW_th per node, keyed by
        backup fuel (``"CH4"``, ``"H2"``).
    hybrid_heating_boilers_file : str
        Path to the hybrid heat pump boiler topology
        (`build_tyndp_hybrid_heating`).
    spatial : SimpleNamespace
        Spatial resolution of the gas buses.
    """
    logger.info("Add TYNDP hybrid heat pumps")

    cop = (
        xr.open_dataarray(cop_profiles_file)
        .sel(heat_system="hybrid", heat_source="air")
        .to_pandas()
        .reindex(n.snapshots)
    )
    hhp_boilers = pd.read_csv(hybrid_heating_boilers_file, index_col="heat_node")

    for fuel, demand_file in thermal_demand_files.items():
        heat_system = f"{fuel} hybrid"
        boiler_tech = "gas boiler" if fuel == "CH4" else "H2 boiler"
        boilers = hhp_boilers.query("fuel == @fuel")

        demand = pd.read_csv(demand_file, index_col=0, parse_dates=True).reindex(
            n.snapshots
        )
        unknown = demand.columns.difference(boilers.index)
        if not unknown.empty:
            logger.warning(
                f"Dropping {fuel} hybrid heat demand of nodes without TYNDP hybrid heat pump: {unknown.tolist()}"
            )
        heat_nodes = demand.columns.intersection(boilers.index)
        elec_buses = pd.Index(
            boilers.elec_bus.groupby(level="heat_node").first().loc[heat_nodes]
        )
        heat_buses = heat_nodes + f" {heat_system} heat"
        n.add(
            "Carrier",
            [
                f"{heat_system} heat",
                f"{heat_system} air heat pump",
                f"{heat_system} {boiler_tech}",
            ],
        )
        n.add(
            "Bus",
            heat_buses,
            location=elec_buses,
            carrier=f"{heat_system} heat",
            unit="MWh_th",
        )
        n.add(
            "Load",
            heat_buses,
            bus=heat_buses,
            carrier=f"{heat_system} heat",
            p_set=demand[heat_nodes].set_axis(heat_buses, axis=1),
        )

        heat_pumps = heat_nodes + f" {heat_system} air heat pump"
        n.add(
            "Link",
            heat_pumps,
            bus0=heat_buses,
            bus1=elec_buses,
            carrier=f"{heat_system} air heat pump",
            efficiency=(1 / cop[elec_buses]).set_axis(heat_pumps, axis=1),
            p_nom=np.inf,
            p_min_pu=-1,
            p_max_pu=0,
        )

        active_boilers = boilers.loc[heat_nodes]
        boiler_nodes = active_boilers.index
        boiler_attrs = dict(
            bus1=boiler_nodes + f" {heat_system} heat",
            carrier=f"{heat_system} {boiler_tech}",
            efficiency=costs.at[f"hybrid {boiler_tech}", "efficiency"],
            p_nom=np.inf,
        )
        if fuel == "CH4":
            n.add(
                "Link",
                boiler_nodes + f" {heat_system} {boiler_tech}",
                bus0=spatial.gas.df.loc[active_boilers.elec_bus, "nodes"].values,
                bus2="co2 atmosphere",
                efficiency2=costs.at["gas", "CO2 intensity"],
                **boiler_attrs,
            )
        else:
            fuel_buses = active_boilers.fuel_bus.values
            n.add(
                "Link",
                boiler_nodes + f" {heat_system} {boiler_tech} " + fuel_buses,
                bus0=fuel_buses,
                **boiler_attrs,
            )


def check_land_transport_shares(shares):
    # Sums up the shares, ignoring None values
    total_share = sum(filter(None, shares))
    if total_share != 1:
        logger.warning(
            f"Total land transport shares sum up to {total_share:.2%},"
            "corresponding to increased or decreased demand assumptions."
        )


def get_temp_efficency(
    car_efficiency,
    temperature,
    deadband_lw,
    deadband_up,
    degree_factor_lw,
    degree_factor_up,
):
    """
    Correct temperature depending on heating and cooling for respective car
    type.
    """
    # temperature correction for EVs
    dd = transport_degree_factor(
        temperature,
        deadband_lw,
        deadband_up,
        degree_factor_lw,
        degree_factor_up,
    )

    temp_eff = 1 / (1 + dd)

    return car_efficiency * temp_eff


def add_EVs(
    n: pypsa.Network,
    avail_profile: pd.DataFrame,
    dsm_profile: pd.DataFrame,
    p_set: pd.Series,
    electric_share: pd.Series,
    number_cars: pd.Series,
    temperature: pd.DataFrame,
    investment_year: int,
    spatial: SimpleNamespace,
    options: dict,
) -> None:
    """
    Add electric vehicle (EV) infrastructure to the network.

    Creates EV batteries, chargers, and optional vehicle-to-grid (V2G) components
    with temperature-dependent efficiency and demand-side management capabilities.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object to be modified
    avail_profile : pd.DataFrame
        Availability profile for EV charging with snapshots as index and nodes as columns
    dsm_profile : pd.DataFrame
        Demand-side management profile defining minimum state of charge
        with snapshots as index and nodes as columns
    p_set : pd.Series
        Base power demand profile for EVs
    electric_share : pd.Series
        Share of electric vehicles per node
    number_cars : pd.Series
        Number of cars per node
    temperature : pd.DataFrame
        Ambient temperature per node and timestamp
    investment_year : int
        Year for which to get the transport shares
    spatial : SimpleNamespace
        Spatial configuration containing at least:
        - nodes: list or Index of node names
    options : dict
        Configuration options containing at least:
        - transport_electric_efficiency: float
        - transport_heating_deadband_lower: float
        - transport_heating_deadband_upper: float
        - EV_lower_degree_factor: float
        - EV_upper_degree_factor: float
        - bev_charge_rate: float
        - bev_charge_efficiency: float
        - bev_dsm: bool
        - bev_energy: float or dict
        - bev_dsm_availability: float or dict
        - v2g: bool

    Returns
    -------
    None
        Modifies the network object in-place by adding EV components

    Notes
    -----
    Components added to the network:
    - EV battery buses for each node
    - EV loads with temperature-corrected efficiency
    - BEV chargers with availability profiles
    - Optional EV battery storage if DSM is enabled
    - Optional V2G links if V2G is enabled

    The function accounts for temperature effects on efficiency and implements
    a rolling average smoothing for the power profile.
    """
    # Add EV battery carrier and buses
    n.add("Carrier", "EV battery")

    n.add(
        "Bus",
        spatial.nodes,
        suffix=" EV battery",
        location=spatial.nodes,
        carrier="EV battery",
        unit="MWh_el",
    )

    # Calculate temperature-corrected efficiency
    car_efficiency = options["transport_electric_efficiency"]
    efficiency = get_temp_efficency(
        car_efficiency,
        temperature,
        options["transport_heating_deadband_lower"],
        options["transport_heating_deadband_upper"],
        options["EV_lower_degree_factor"],
        options["EV_upper_degree_factor"],
    )

    # Apply rolling average smoothing to power profile
    p_shifted = (p_set + cycling_shift(p_set, 1) + cycling_shift(p_set, 2)) / 3
    cyclic_eff = p_set.div(p_shifted)
    efficiency *= cyclic_eff

    # Calculate load profile
    profile = electric_share * p_set.div(efficiency)

    # Add EV load
    n.add(
        "Load",
        spatial.nodes,
        suffix=" land transport EV",
        bus=spatial.nodes + " EV battery",
        carrier="land transport EV",
        p_set=profile.loc[n.snapshots],
    )

    # Add BEV chargers
    p_nom = number_cars * options["bev_charge_rate"] * electric_share
    n.add(
        "Link",
        spatial.nodes,
        suffix=" BEV charger",
        bus0=spatial.nodes,
        bus1=spatial.nodes + " EV battery",
        p_nom=p_nom,
        carrier="BEV charger",
        p_max_pu=avail_profile.loc[n.snapshots, spatial.nodes],
        lifetime=1,
        efficiency=options["bev_charge_efficiency"],
    )

    # Add demand-side management components if enabled
    if options["bev_dsm"]:
        e_nom = (
            number_cars
            * get(options["bev_energy"], investment_year)
            * get(options["bev_dsm_availability"], investment_year)
            * electric_share
        )

        n.add(
            "Store",
            spatial.nodes,
            suffix=" EV battery",
            bus=spatial.nodes + " EV battery",
            carrier="EV battery",
            e_cyclic=True,
            e_nom=e_nom,
            e_max_pu=1,
            e_min_pu=dsm_profile.loc[n.snapshots, spatial.nodes],
        )

        # Add vehicle-to-grid if enabled
        if options["v2g"]:
            n.add(
                "Link",
                spatial.nodes,
                suffix=" V2G",
                bus1=spatial.nodes,
                bus0=spatial.nodes + " EV battery",
                p_nom=p_nom * get(options["bev_dsm_availability"], investment_year),
                carrier="V2G",
                p_max_pu=avail_profile.loc[n.snapshots, spatial.nodes],
                lifetime=1,
                efficiency=options["bev_charge_efficiency"],
            )


def add_fuel_cell_cars(
    n: pypsa.Network,
    p_set: pd.Series,
    fuel_cell_share: float,
    temperature: pd.Series,
    options: dict,
    spatial: SimpleNamespace,
) -> None:
    """
    Add hydrogen fuel cell vehicles to the network as hydrogen loads.

    Creates temperature-dependent hydrogen demand profiles for fuel cell vehicles
    based on transport energy demand, fuel cell share, and temperature-dependent
    efficiency factors.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object to be modified
    p_set : pd.Series
        Base transport energy demand profile
    fuel_cell_share : float
        Share of transport demand met by fuel cell vehicles (between 0 and 1)
    temperature : pd.Series
        Temperature time series used for efficiency correction
    options : dict
        Configuration options containing at least:
        - transport_fuel_cell_efficiency: float
          Base efficiency of fuel cell vehicles
        - transport_heating_deadband_lower: float
          Lower temperature threshold for efficiency correction
        - transport_heating_deadband_upper: float
          Upper temperature threshold for efficiency correction
        - ICE_lower_degree_factor: float
          Efficiency correction factor for low temperatures
        - ICE_upper_degree_factor: float
          Efficiency correction factor for high temperatures
    spatial : SimpleNamespace
        Spatial configuration containing at least:
        - nodes: list of network nodes
        - h2.nodes: list of hydrogen bus locations

    Returns
    -------
    None
        Modifies the network object in-place by adding fuel cell vehicle loads

    Notes
    -----
    The hydrogen demand is calculated by:
    1. Applying temperature-dependent efficiency corrections
    2. Converting transport energy demand to hydrogen demand
    3. Scaling by the fuel cell vehicle share
    """
    car_efficiency = options["transport_fuel_cell_efficiency"]

    # Calculate temperature-corrected efficiency
    efficiency = get_temp_efficency(
        car_efficiency,
        temperature,
        options["transport_heating_deadband_lower"],
        options["transport_heating_deadband_upper"],
        options["ICE_lower_degree_factor"],
        options["ICE_upper_degree_factor"],
    )

    # Calculate hydrogen demand profile
    profile = fuel_cell_share * p_set.div(efficiency)

    # Add hydrogen load for fuel cell vehicles
    n.add(
        "Load",
        spatial.nodes,
        suffix=" land transport fuel cell",
        bus=spatial.h2.nodes,
        carrier="land transport fuel cell",
        p_set=profile.loc[n.snapshots],
    )


def add_ice_cars(
    n: pypsa.Network,
    costs: pd.DataFrame,
    p_set: pd.DataFrame,
    ice_share: pd.DataFrame,
    temperature: pd.DataFrame,
    cf_industry: pd.DataFrame,
    spatial: SimpleNamespace,
    options: dict,
) -> None:
    """
    Add internal combustion engine (ICE) vehicles to the network.

    Creates the necessary infrastructure for representing ICE vehicles in the
    transport sector, including oil buses, temperature-dependent efficiency,
    and CO2 emissions. Can model demand either regionally or aggregated at EU level.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object to be modified
    costs : pd.DataFrame
        Technology cost assumptions with technologies as index and cost parameters
        as columns, must include 'oil' with 'CO2 intensity'
    p_set : pd.DataFrame
        Transport demand time series
    ice_share : pd.DataFrame
        Share of internal combustion engines in transport demand
    temperature : pd.DataFrame
        Hourly temperature time series per node
    cf_industry : pd.DataFrame
        Industrial capacity factors for oil demand
    spatial : SimpleNamespace
        Spatial resolution configuration containing at least:
        - oil.land_transport: names for transport nodes
        - oil.demand_locations: locations of demand
        - oil.nodes: names of oil supply nodes
    options : dict
        Configuration options containing at least:
        - transport_ice_efficiency: float for baseline ICE efficiency
        - transport_heating_deadband_lower: float for lower temperature threshold
        - transport_heating_deadband_upper: float for upper temperature threshold
        - ICE_lower_degree_factor: float for low temperature efficiency impact
        - ICE_upper_degree_factor: float for high temperature efficiency impact
        - regional_oil_demand: bool for regional vs EU-wide demand modeling

    Returns
    -------
    None
        Modifies the network object in-place by adding ICE-related components

    Notes
    -----
    The function adds:
    - Oil carrier buses
    - Temperature-dependent transport oil demand
    - Links from oil supply to transport with CO2 emissions
    """
    add_carrier_buses(
        n=n,
        carrier="oil",
        costs=costs,
        spatial=spatial,
        options=options,
        cf_industry=cf_industry,
    )

    car_efficiency = options["transport_ice_efficiency"]

    # Calculate temperature-corrected efficiency
    efficiency = get_temp_efficency(
        car_efficiency,
        temperature,
        options["transport_heating_deadband_lower"],
        options["transport_heating_deadband_upper"],
        options["ICE_lower_degree_factor"],
        options["ICE_upper_degree_factor"],
    )

    # Calculate oil demand profile
    profile = ice_share * p_set.div(efficiency).rename(
        columns=lambda x: x + " land transport oil"
    )

    if not options["regional_oil_demand"]:
        profile = profile.sum(axis=1).to_frame(name="EU land transport oil")

    # Add transport oil buses
    n.add(
        "Bus",
        spatial.oil.land_transport,
        location=spatial.oil.demand_locations,
        carrier="land transport oil",
        unit="land transport",
    )

    # Add transport oil demand
    n.add(
        "Load",
        spatial.oil.land_transport,
        bus=spatial.oil.land_transport,
        carrier="land transport oil",
        p_set=profile.loc[n.snapshots],
    )

    # Add oil supply links with CO2 emissions
    n.add(
        "Link",
        spatial.oil.land_transport,
        bus0=spatial.oil.nodes,
        bus1=spatial.oil.land_transport,
        bus2="co2 atmosphere",
        carrier="land transport oil",
        efficiency2=costs.at["oil", "CO2 intensity"],
        p_nom_extendable=True,
    )


def add_land_transport(
    n,
    costs,
    transport_demand_file,
    transport_data_file,
    avail_profile_file,
    dsm_profile_file,
    temp_air_total_file,
    cf_industry,
    options,
    spatial,
    investment_year,
    nodes,
) -> None:
    """
    Add land transport demand and infrastructure to the network.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object
    costs : pd.DataFrame
        Cost assumptions for different technologies
    transport_demand_file : str
        Path to CSV file containing transport demand in driven km [100 km]
    transport_data_file : str
        Path to CSV file containing number of cars per region
    avail_profile_file : str
        Path to CSV file containing availability profiles
    dsm_profile_file : str
        Path to CSV file containing demand-side management profiles
    temp_air_total_file : str
        Path to netCDF file containing air temperature data
    options : dict
        Dictionary containing configuration options, specifically:
        - land_transport_fuel_cell_share
        - land_transport_electric_share
        - land_transport_ice_share
    spatial : SimpleNamespace
        Configuration options containing at least spatial information on nodes, h2 and oil
    investment_year : int
        Year for which to get the transport shares
    nodes : list-like
        List of spatial nodes to consider

    Returns
    -------
    None
        Modifies the network object in-place by adding transport-related
        components and their properties.

    Notes
    -----
    The function adds different types of land transport (electric vehicles,
    fuel cell vehicles, and internal combustion engines) to the network
    based on specified shares and profiles.
    """
    if logger:
        logger.info("Add land transport")

    # read in transport demand in units driven km [100 km]
    transport = pd.read_csv(transport_demand_file, index_col=0, parse_dates=True)
    number_cars = pd.read_csv(transport_data_file, index_col=0)["number cars"]
    avail_profile = pd.read_csv(avail_profile_file, index_col=0, parse_dates=True)
    dsm_profile = pd.read_csv(dsm_profile_file, index_col=0, parse_dates=True)

    # exogenous share of passenger car type
    engine_types = ["fuel_cell", "electric", "ice"]
    shares = pd.Series()
    for engine in engine_types:
        share_key = f"land_transport_{engine}_share"
        shares[engine] = get(options[share_key], investment_year)
        if logger:
            logger.info(f"{engine} share: {shares[engine] * 100}%")

    check_land_transport_shares(shares)

    p_set = transport[nodes]

    # temperature for correction factor for heating/cooling
    # TODO: PyPSA-Eur merge issue - reindex needed because pop_layout covers TYNDP
    # nodes without an own Voronoi region (e.g. ITVI, LUF1), so they are missing
    # from the region-based temperature
    temperature = (
        xr.open_dataarray(temp_air_total_file).to_pandas().reindex(columns=nodes)
    )
    temperature = temperature.apply(lambda col: col.fillna(temperature.mean(axis=1)))

    if shares["electric"] > 0:
        add_EVs(
            n,
            avail_profile,
            dsm_profile,
            p_set,
            shares["electric"],
            number_cars,
            temperature,
            investment_year,
            spatial,
            options,
        )

    if shares["fuel_cell"] > 0:
        add_fuel_cell_cars(
            n=n,
            p_set=p_set,
            fuel_cell_share=shares["fuel_cell"],
            temperature=temperature,
            options=options,
            spatial=spatial,
        )
    if shares["ice"] > 0:
        add_ice_cars(
            n,
            costs,
            p_set,
            shares["ice"],
            temperature,
            cf_industry,
            spatial,
            options,
        )


def build_heat_demand(
    n,
    hourly_heat_demand_file,
    pop_weighted_energy_totals,
    heating_efficiencies,
):
    """
    Build heat demand time series and adjust electricity load to account for electric heating.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object
    hourly_heat_demand_file : str
        Path to netCDF file containing hourly heat demand data
    pop_weighted_energy_totals : pd.DataFrame
        Population-weighted energy totals containing columns for total and
        electricity consumption for different sectors and uses
    heating_efficiencies : dict
        Dictionary mapping sector and use combinations to their heating efficiencies

    Returns
    -------
    pd.DataFrame
        Heat demand time series with hierarchical columns for different sectors
        and uses (residential/services, water/space)

    Notes
    -----
    The function:
    - Constructs heat demand profiles for different sectors and uses
    - Adjusts the electricity load profiles by subtracting electric heating
    - Modifies the network object in-place by updating n.loads_t.p_set
    """
    heat_demand_shape = (
        xr.open_dataset(hourly_heat_demand_file).to_dataframe().unstack(level=1)
    )

    sectors = [sector.value for sector in HeatSector]
    uses = ["water", "space"]

    heat_demand = {}
    electric_heat_supply = {}
    for sector, use in product(sectors, uses):
        name = f"{sector} {use}"

        # efficiency for final energy to thermal energy service
        eff = pop_weighted_energy_totals.index.str[:2].map(
            heating_efficiencies[f"total {sector} {use} efficiency"]
        )

        heat_demand[name] = (
            heat_demand_shape[name] / heat_demand_shape[name].sum()
        ).multiply(pop_weighted_energy_totals[f"total {sector} {use}"] * eff) * 1e6
        electric_heat_supply[name] = (
            heat_demand_shape[name] / heat_demand_shape[name].sum()
        ).multiply(pop_weighted_energy_totals[f"electricity {sector} {use}"]) * 1e6

    heat_demand = pd.concat(heat_demand, axis=1)
    electric_heat_supply = pd.concat(electric_heat_supply, axis=1)

    # subtract from electricity load since heat demand already in heat_demand
    electric_nodes = n.loads.index[n.loads.carrier == "electricity"]
    n.loads_t.p_set[electric_nodes] = (
        n.loads_t.p_set[electric_nodes]
        - electric_heat_supply.T.groupby(level=1).sum().T[electric_nodes]
    )

    return heat_demand


def add_heat(
    n: pypsa.Network,
    costs: pd.DataFrame,
    cop_profiles_file: str,
    direct_heat_source_utilisation_profile_file: str,
    hourly_heat_demand_total_file: str,
    ptes_e_max_pu_file: str,
    ptes_direct_utilisation_profile: str,
    ates_e_nom_max: str,
    ates_capex_as_fraction_of_geothermal_heat_source: float,
    ates_recovery_factor: float,
    enable_ates: bool,
    ates_marginal_cost_charger: float,
    district_heat_share_file: str,
    solar_thermal_total_file: str,
    retro_cost_file: str,
    floor_area_file: str,
    heat_source_profile_files: dict[str, str],
    heat_dsm_profile_file: str,
    params: dict,
    pop_weighted_energy_totals: pd.DataFrame,
    heating_efficiencies: pd.DataFrame,
    pop_layout: pd.DataFrame,
    spatial: object,
    options: dict,
    investment_year: int,
):
    """
    Add heat sector to the network including heat demand, heat pumps, storage, and conversion technologies.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network object
    costs : pd.DataFrame
        DataFrame containing cost information for different technologies
    cop_profiles_file : str
        Path to NetCDF file containing coefficient of performance (COP) values for heat pumps
    direct_heat_source_utilisation_profile_file : str
        Path to NetCDF file containing direct heat source utilisation profiles
    hourly_heat_demand_total_file : str
        Path to CSV file containing hourly heat demand data
    ptes_e_max_pu_file : str
        Path to CSV file containing pit thermal energy storage max energy per unit profiles.
    ptes_direct_utilisation_profile : str
        Path to file containing pit thermal energy storage direct utilisation profiles.
    ates_e_nom_max : str
        Path to file containing aquifer thermal energy storage nominal max energy.
    ates_capex_as_fraction_of_geothermal_heat_source : float
        ATES capital cost as fraction of geothermal heat source cost.
    ates_recovery_factor : float
        ATES recovery factor.
    enable_ates : bool
        Whether to enable aquifer thermal energy storage.
    ates_marginal_cost_charger : float
        Marginal cost for ATES charger.
    district_heat_share_file : str
        Path to CSV file containing district heating share information
    solar_thermal_total_file : str
        Path to NetCDF file containing solar thermal generation data
    retro_cost_file : str
        Path to CSV file containing retrofitting costs
    floor_area_file : str
        Path to CSV file containing floor area data
    heat_source_profile_files : dict[str, str]
        Dictionary mapping heat source names to their data file paths
    heat_dsm_profile_file : str
        Path to CSV file containing demand-side management profiles for heat
    params : dict
        Dictionary containing parameters including:
        - heat_pump_sources
        - heat_utilisation_potentials
        - direct_utilisation_heat_sources
    pop_weighted_energy_totals : pd.DataFrame
        Population-weighted energy totals by region
    heating_efficiencies : pd.DataFrame
        Heating system efficiencies
    pop_layout : pd.DataFrame
        Population layout data with columns for fraction and country
    spatial : object
        Object containing spatial data with attributes for different carriers (gas, co2, etc.)
    options : dict
        Dictionary containing configuration options for heat sector components
    investment_year : int
        Year for which to get the heat sector components and costs

    Returns
    -------
    None
        Modifies the network object in-place by adding heat sector components

    Notes
    -----
    The function adds various heat sector components to the network including:
    - Heat demand for different sectors (residential, services)
    - Heat pumps with different heat sources
    - Thermal energy storage if enabled
    - Gas boilers if enabled
    - Solar thermal if enabled
    - Combined heat and power (CHP) plants if enabled
    - Building retrofitting options if enabled
    """
    logger.info("Add heat sector")

    sectors = [sector.value for sector in HeatSector]

    heat_demand = build_heat_demand(
        n,
        hourly_heat_demand_total_file,
        pop_weighted_energy_totals,
        heating_efficiencies,
    )

    cop = xr.open_dataarray(cop_profiles_file)
    direct_heat_profile = xr.open_dataarray(direct_heat_source_utilisation_profile_file)
    district_heat_info = pd.read_csv(district_heat_share_file, index_col=0)
    dist_fraction = district_heat_info["district fraction of node"]
    urban_fraction = district_heat_info["urban fraction"]

    # NB: must add costs of central heating afterwards (EUR 400 / kWpeak, 50a, 1% FOM from Fraunhofer ISE)

    # exogenously reduce space heat demand
    if options["reduce_space_heat_exogenously"]:
        dE = get(options["reduce_space_heat_exogenously_factor"], investment_year)
        logger.info(f"Assumed space heat reduction of {dE:.2%}")
        for sector in sectors:
            heat_demand[sector + " space"] = (1 - dE) * heat_demand[sector + " space"]

    if options["solar_thermal"]:
        solar_thermal = (
            xr.open_dataarray(solar_thermal_total_file)
            .to_pandas()
            .reindex(index=n.snapshots)
        )
        # 1e3 converts from W/m^2 to MW/(1000m^2) = kW/m^2
        solar_thermal = options["solar_cf_correction"] * solar_thermal / 1e3

    for heat_system in (
        HeatSystem
    ):  # this loops through all heat systems defined in _entities.HeatSystem
        overdim_factor = options["overdimension_heat_generators"][
            heat_system.central_or_decentral
        ]
        if heat_system == HeatSystem.URBAN_CENTRAL:
            nodes = dist_fraction.index[dist_fraction > 0]
        else:
            nodes = pop_layout.index

        n.add("Carrier", f"{heat_system} heat")

        n.add(
            "Bus",
            nodes + f" {heat_system.value} heat",
            location=nodes,
            carrier=f"{heat_system.value} heat",
            unit="MWh_th",
        )

        # if heat_system == HeatSystem.URBAN_CENTRAL and options["central_heat_vent"]:
        if options["heat_vent"][heat_system.system_type.value]:
            n.add(
                "Generator",
                nodes + f" {heat_system} heat vent",
                bus=nodes + f" {heat_system} heat",
                location=nodes,
                carrier=f"{heat_system} heat vent",
                p_nom_extendable=True,
                p_max_pu=0,
                p_min_pu=-1,
                unit="MWh_th",
                marginal_cost=-params["sector"]["marginal_cost_heat_vent"],
            )

        ## Add heat load
        factor = heat_system.heat_demand_weighting(
            urban_fraction=urban_fraction[nodes], dist_fraction=dist_fraction[nodes]
        )
        if heat_system != HeatSystem.URBAN_CENTRAL:
            heat_load = (
                heat_demand[
                    [
                        heat_system.sector.value + " water",
                        heat_system.sector.value + " space",
                    ]
                ]
                .T.groupby(level=1)
                .sum()
                .T[nodes]
                .multiply(factor)
            )

        else:
            heat_load = (
                heat_demand.T.groupby(level=1)
                .sum()
                .T[nodes]
                .multiply(
                    factor * (1 + options["district_heating"]["district_heating_loss"])
                )
            )

        n.add(
            "Load",
            nodes,
            suffix=f" {heat_system} heat",
            bus=nodes + f" {heat_system} heat",
            carrier=f"{heat_system} heat",
            p_set=heat_load.loc[n.snapshots],
        )

        if options["residential_heat"]["dsm"]["enable"] and heat_system in [
            HeatSystem.RESIDENTIAL_RURAL,
            HeatSystem.RESIDENTIAL_URBAN_DECENTRAL,
            HeatSystem.URBAN_CENTRAL,
        ]:
            factor = heat_system.heat_demand_weighting(
                urban_fraction=urban_fraction[nodes], dist_fraction=dist_fraction[nodes]
            )

            heat_dsm_profile = pd.read_csv(
                heat_dsm_profile_file,
                header=1,
                index_col=0,
                parse_dates=True,
            )[nodes].reindex(n.snapshots)

            e_nom = (
                heat_demand[["residential space"]]
                .T.groupby(level=1)
                .sum()
                .T[nodes]
                .multiply(factor)
            )

            heat_dsm_restriction_value = options["residential_heat"]["dsm"][
                "restriction_value"
            ].get(investment_year)
            heat_dsm_profile = heat_dsm_profile * heat_dsm_restriction_value
            e_nom = e_nom.max()

            # Allow to overshoot or undercool the target temperatures / heat demand in dsm
            e_min_pu, e_max_pu = 0, 0
            if "overheat" in options["residential_heat"]["dsm"]["direction"]:
                e_max_pu = heat_dsm_profile
            if "undercool" in options["residential_heat"]["dsm"]["direction"]:
                e_min_pu = (-1) * heat_dsm_profile

            # Thermal (standing) losses of buildings assumed to be the same as decentralized water tanks
            n.add(
                "Store",
                nodes,
                suffix=f" {heat_system} heat dsm",
                bus=nodes + f" {heat_system} heat",
                carrier=f"{heat_system} heat dsm",
                standing_loss=costs.at[
                    "decentral water tank storage", "standing_losses"
                ]
                / 100,  # convert %/hour into unit/hour
                e_cyclic=True,
                e_nom=e_nom,
                e_max_pu=e_max_pu,
                e_min_pu=e_min_pu,
            )

            logger.info(f"Adding DSM in {heat_system} heating.")

        if options["tes"]:
            n.add("Carrier", f"{heat_system} water tanks")

            n.add(
                "Bus",
                nodes + f" {heat_system} water tanks",
                location=nodes,
                carrier=f"{heat_system} water tanks",
                unit="MWh_th",
            )

            energy_to_power_ratio_water_tanks = costs.at[
                heat_system.central_or_decentral + " water tank storage",
                "energy to power ratio",
            ]

            n.add(
                "Link",
                nodes,
                suffix=f" {heat_system} water tanks charger",
                bus0=nodes + f" {heat_system} heat",
                bus1=nodes + f" {heat_system} water tanks",
                efficiency=costs.at[
                    heat_system.central_or_decentral + " water tank charger",
                    "efficiency",
                ],
                carrier=f"{heat_system} water tanks charger",
                p_nom_extendable=True,
                marginal_cost=costs.at["water tank charger", "marginal_cost"],
                lifetime=costs.at[
                    heat_system.central_or_decentral + " water tank storage", "lifetime"
                ],
            )

            n.add(
                "Link",
                nodes,
                suffix=f" {heat_system} water tanks discharger",
                bus0=nodes + f" {heat_system} water tanks",
                bus1=nodes + f" {heat_system} heat",
                carrier=f"{heat_system} water tanks discharger",
                efficiency=costs.at[
                    heat_system.central_or_decentral + " water tank discharger",
                    "efficiency",
                ],
                p_nom_extendable=True,
                lifetime=costs.at[
                    heat_system.central_or_decentral + " water tank storage", "lifetime"
                ],
            )

            n.links.loc[
                nodes + f" {heat_system} water tanks charger", "energy to power ratio"
            ] = energy_to_power_ratio_water_tanks

            n.add(
                "Store",
                nodes,
                suffix=f" {heat_system} water tanks",
                bus=nodes + f" {heat_system} water tanks",
                e_cyclic=True,
                e_nom_extendable=True,
                carrier=f"{heat_system} water tanks",
                standing_loss=costs.at[
                    heat_system.central_or_decentral + " water tank storage",
                    "standing_losses",
                ]
                / 100,  # convert %/hour into unit/hour
                capital_cost=costs.at[
                    heat_system.central_or_decentral + " water tank storage",
                    "capital_cost",
                ],
                lifetime=costs.at[
                    heat_system.central_or_decentral + " water tank storage", "lifetime"
                ],
            )

            if heat_system == HeatSystem.URBAN_CENTRAL:
                n.add("Carrier", f"{heat_system} water pits")

                n.add(
                    "Bus",
                    nodes + f" {heat_system} water pits",
                    location=nodes,
                    carrier=f"{heat_system} water pits",
                    unit="MWh_th",
                )

                energy_to_power_ratio_water_pit = costs.at[
                    "central water pit storage", "energy to power ratio"
                ]

                n.add(
                    "Link",
                    nodes,
                    suffix=f" {heat_system} water pits charger",
                    bus0=nodes + f" {heat_system} heat",
                    bus1=nodes + f" {heat_system} water pits",
                    efficiency=costs.at[
                        "central water pit charger",
                        "efficiency",
                    ],
                    carrier=f"{heat_system} water pits charger",
                    p_nom_extendable=True,
                    lifetime=costs.at["central water pit storage", "lifetime"],
                    marginal_cost=costs.at[
                        "central water pit charger", "marginal_cost"
                    ],
                )

                if options["district_heating"]["ptes"]["supplemental_heating"][
                    "enable"
                ]:
                    ptes_supplemental_heating_required = (
                        xr.open_dataarray(ptes_direct_utilisation_profile)
                        .sel(name=nodes)
                        .to_pandas()
                        .reindex(index=n.snapshots)
                    )
                else:
                    ptes_supplemental_heating_required = 1

                n.add(
                    "Link",
                    nodes,
                    suffix=f" {heat_system} water pits discharger",
                    bus0=nodes + f" {heat_system} water pits",
                    bus1=nodes + f" {heat_system} heat",
                    carrier=f"{heat_system} water pits discharger",
                    efficiency=costs.at[
                        "central water pit discharger",
                        "efficiency",
                    ]
                    * ptes_supplemental_heating_required,
                    p_nom_extendable=True,
                    lifetime=costs.at["central water pit storage", "lifetime"],
                )
                n.links.loc[
                    nodes + f" {heat_system} water pits charger",
                    "energy to power ratio",
                ] = energy_to_power_ratio_water_pit

                if options["district_heating"]["ptes"]["dynamic_capacity"]:
                    # Load pre-calculated e_max_pu profiles
                    e_max_pu_data = xr.open_dataarray(ptes_e_max_pu_file)
                    e_max_pu = (
                        e_max_pu_data.sel(name=nodes)
                        .to_pandas()
                        .reindex(index=n.snapshots)
                    )
                else:
                    e_max_pu = 1

                n.add(
                    "Store",
                    nodes,
                    suffix=f" {heat_system} water pits",
                    bus=nodes + f" {heat_system} water pits",
                    e_cyclic=True,
                    e_nom_extendable=True,
                    e_max_pu=e_max_pu,
                    carrier=f"{heat_system} water pits",
                    standing_loss=costs.at[
                        "central water pit storage", "standing_losses"
                    ]
                    / 100,  # convert %/hour into unit/hour
                    capital_cost=costs.at["central water pit storage", "capital_cost"],
                    lifetime=costs.at["central water pit storage", "lifetime"],
                )

        if enable_ates and heat_system == HeatSystem.URBAN_CENTRAL:
            n.add("Carrier", f"{heat_system} aquifer thermal energy storage")

            n.add(
                "Bus",
                nodes + f" {heat_system} aquifer thermal energy storage",
                location=nodes,
                carrier=f"{heat_system} aquifer thermal energy storage",
                unit="MWh_th",
            )

            n.add(
                "Link",
                nodes + f" {heat_system} aquifer thermal energy storage charger",
                bus0=nodes + f" {heat_system} heat",
                bus1=nodes + f" {heat_system} aquifer thermal energy storage",
                efficiency=1.0,
                carrier=f"{heat_system} aquifer thermal energy storage charger",
                p_nom_extendable=True,
                lifetime=costs.at["central geothermal heat source", "lifetime"],
                marginal_cost=ates_marginal_cost_charger,
                capital_cost=costs.at["central geothermal heat source", "capital_cost"]
                * ates_capex_as_fraction_of_geothermal_heat_source
                / 2,
            )

            n.add(
                "Link",
                nodes + f" {heat_system} aquifer thermal energy storage discharger",
                bus1=nodes + f" {heat_system} heat",
                bus0=nodes + f" {heat_system} aquifer thermal energy storage",
                efficiency=1.0,
                carrier=f"{heat_system} aquifer thermal energy storage discharger",
                p_nom_extendable=True,
                lifetime=costs.at["central geothermal heat source", "lifetime"],
                capital_cost=costs.at["central geothermal heat source", "capital_cost"]
                * ates_capex_as_fraction_of_geothermal_heat_source
                / 2,
            )

            ates_e_nom_max = pd.read_csv(ates_e_nom_max, index_col=0)["ates_potential"]
            n.add(
                "Store",
                nodes,
                suffix=f" {heat_system} aquifer thermal energy storage",
                bus=nodes + f" {heat_system} aquifer thermal energy storage",
                e_cyclic=True,
                e_nom_extendable=True,
                e_nom_max=ates_e_nom_max[nodes],
                carrier=f"{heat_system} aquifer thermal energy storage",
                standing_loss=1 - ates_recovery_factor ** (1 / 8760),
                lifetime=costs.at["central geothermal heat source", "lifetime"],
            )

        ## Add heat pumps
        for heat_source in params.heat_pump_sources[heat_system.system_type.value]:
            costs_name_heat_pump = heat_system.heat_pump_costs_name(heat_source)

            cop_heat_pump = (
                cop.sel(
                    heat_system=heat_system.system_type.value,
                    heat_source=heat_source,
                    name=nodes,
                )
                .to_pandas()
                .reindex(index=n.snapshots)
                if options["time_dep_hp_cop"]
                else costs.loc[[costs_name_heat_pump], ["efficiency"]]
            )

            if heat_source in params.limited_heat_sources:
                # get potential
                p_max_source = pd.read_csv(
                    heat_source_profile_files[heat_source],
                    index_col=0,
                    parse_dates=True,
                ).squeeze()[nodes]

                # if only dimension is nodes, convert series to dataframe with columns as nodes and index as snapshots
                if p_max_source.ndim == 1:
                    p_max_source = pd.DataFrame(
                        [p_max_source] * len(n.snapshots),
                        index=n.snapshots,
                        columns=nodes,
                    )

                # add resource
                heat_carrier = f"{heat_system} {heat_source} heat"
                n.add("Carrier", heat_carrier)
                n.add(
                    "Bus",
                    nodes,
                    location=nodes,
                    suffix=f" {heat_carrier}",
                    carrier=heat_carrier,
                )

                # TODO: implement better handling of zero-cost heat sources
                try:
                    capital_cost = (
                        costs.at[
                            heat_system.heat_source_costs_name(heat_source),
                            "capital_cost",
                        ]
                        * overdim_factor
                    )
                    lifetime = costs.at[
                        heat_system.heat_source_costs_name(heat_source), "lifetime"
                    ]
                except KeyError:
                    logger.warning(
                        f"Heat source {heat_source} not found in cost data. Assuming zero cost and infinite lifetime."
                    )
                    capital_cost = 0.0
                    lifetime = np.inf

                n.add(
                    "Generator",
                    nodes,
                    suffix=f" {heat_carrier}",
                    bus=nodes + f" {heat_carrier}",
                    carrier=heat_carrier,
                    p_nom_extendable=True,
                    capital_cost=capital_cost,
                    lifetime=lifetime,
                    p_nom_max=p_max_source.max(),
                    p_max_pu=p_max_source / p_max_source.max(),
                )
                # add heat pump converting source heat + electricity to urban central heat
                n.add(
                    "Link",
                    nodes,
                    suffix=f" {heat_system} {heat_source} heat pump",
                    bus0=nodes + f" {heat_system} heat",
                    bus1=nodes,
                    bus2=nodes + f" {heat_carrier}",
                    carrier=f"{heat_system} {heat_source} heat pump",
                    efficiency=(1 / cop_heat_pump.clip(lower=0.001)).squeeze(),
                    efficiency2=(1 - (1 / cop_heat_pump.clip(lower=0.001))).squeeze(),
                    capital_cost=costs.at[costs_name_heat_pump, "capital_cost"]
                    * overdim_factor,
                    p_nom_extendable=True,
                    p_min_pu=(
                        -cop_heat_pump / cop_heat_pump.clip(lower=0.001)
                    ).squeeze(),
                    p_max_pu=0,
                    lifetime=costs.at[costs_name_heat_pump, "lifetime"],
                )

                if heat_source in params.direct_utilisation_heat_sources:
                    # 1 if source temperature exceeds forward temperature, 0 otherwise:
                    efficiency_direct_utilisation = (
                        direct_heat_profile.sel(
                            heat_source=heat_source,
                            name=nodes,
                        )
                        .to_pandas()
                        .reindex(index=n.snapshots)
                    )
                    # add link for direct usage of heat source when source temperature exceeds forward temperature
                    n.add(
                        "Link",
                        nodes,
                        suffix=f" {heat_system} {heat_source} heat direct utilisation",
                        bus0=nodes + f" {heat_carrier}",
                        bus1=nodes + f" {heat_system} heat",
                        efficiency=efficiency_direct_utilisation,
                        carrier=f"{heat_system} {heat_source} heat direct utilisation",
                        p_nom_extendable=True,
                    )

            if (
                not options["district_heating"]["ptes"]["supplemental_heating"][
                    "enable"
                ]
                and options["district_heating"]["ptes"]["supplemental_heating"][
                    "booster_heat_pump"
                ]
            ):
                raise ValueError(
                    "'booster_heat_pump' is true, but 'enable' is false in 'supplemental_heating'."
                )

            if (
                heat_source in params.temperature_limited_stores
                and options["district_heating"]["ptes"]["supplemental_heating"][
                    "enable"
                ]
                and options["district_heating"]["ptes"]["supplemental_heating"][
                    "booster_heat_pump"
                ]
            ):
                n.add(
                    "Link",
                    nodes,
                    suffix=f" {heat_system} {heat_source} heat pump",
                    bus0=nodes + f" {heat_system} heat",
                    bus1=nodes,
                    bus2=nodes + f" {heat_system} water pits",
                    carrier=f"{heat_system} {heat_source} heat pump",
                    efficiency=(1 / (cop_heat_pump - 1).clip(lower=0.001)).squeeze(),
                    efficiency2=(1 - 1 / cop_heat_pump.clip(lower=0.001)).squeeze(),
                    capital_cost=costs.at[costs_name_heat_pump, "capital_cost"]
                    * overdim_factor,
                    p_nom_extendable=True,
                    p_min_pu=(
                        -cop_heat_pump / cop_heat_pump.clip(lower=0.001)
                    ).squeeze(),
                    p_max_pu=0,
                    lifetime=costs.at[costs_name_heat_pump, "lifetime"],
                )

            else:
                n.add(
                    "Link",
                    nodes,
                    suffix=f" {heat_system} {heat_source} heat pump",
                    bus0=nodes + f" {heat_system} heat",
                    bus1=nodes,
                    carrier=f"{heat_system} {heat_source} heat pump",
                    efficiency=(1 / cop_heat_pump.clip(lower=0.001)).squeeze(),
                    capital_cost=costs.at[costs_name_heat_pump, "capital_cost"]
                    * overdim_factor,
                    p_min_pu=(
                        -cop_heat_pump / cop_heat_pump.clip(lower=0.001)
                    ).squeeze(),
                    p_max_pu=0,
                    p_nom_extendable=True,
                    lifetime=costs.at[costs_name_heat_pump, "lifetime"],
                )

        if options["resistive_heaters"]:
            key = f"{heat_system.central_or_decentral} resistive heater"

            n.add(
                "Link",
                nodes + f" {heat_system} resistive heater",
                bus0=nodes,
                bus1=nodes + f" {heat_system} heat",
                carrier=f"{heat_system} resistive heater",
                efficiency=costs.at[key, "efficiency"],
                capital_cost=costs.at[key, "efficiency"]
                * costs.at[key, "capital_cost"]
                * overdim_factor,
                p_nom_extendable=True,
                lifetime=costs.at[key, "lifetime"],
            )

        if options["boilers"]:
            key = f"{heat_system.central_or_decentral} gas boiler"

            n.add(
                "Link",
                nodes + f" {heat_system} gas boiler",
                p_nom_extendable=True,
                bus0=spatial.gas.df.loc[nodes, "nodes"].values,
                bus1=nodes + f" {heat_system} heat",
                bus2="co2 atmosphere",
                carrier=f"{heat_system} gas boiler",
                efficiency=costs.at[key, "efficiency"],
                efficiency2=costs.at["gas", "CO2 intensity"],
                capital_cost=costs.at[key, "efficiency"]
                * costs.at[key, "capital_cost"]
                * overdim_factor,
                lifetime=costs.at[key, "lifetime"],
            )

        if options["solar_thermal"]:
            n.add("Carrier", f"{heat_system} solar thermal")

            n.add(
                "Generator",
                nodes,
                suffix=f" {heat_system} solar thermal collector",
                bus=nodes + f" {heat_system} heat",
                carrier=f"{heat_system} solar thermal",
                p_nom_extendable=True,
                capital_cost=costs.at[
                    heat_system.central_or_decentral + " solar thermal", "capital_cost"
                ]
                * overdim_factor,
                p_max_pu=solar_thermal[nodes],
                lifetime=costs.at[
                    heat_system.central_or_decentral + " solar thermal", "lifetime"
                ],
            )

        if options["chp"]["enable"] and heat_system == HeatSystem.URBAN_CENTRAL:
            # add non-biomass CHP; biomass CHP is added in biomass section
            for fuel in options["chp"]["fuel"]:
                if fuel == "solid biomass":
                    # Solid biomass CHP is added in add_biomass
                    continue
                fuel_nodes = getattr(spatial, fuel).df
                n.add(
                    "Link",
                    nodes + f" urban central {fuel} CHP",
                    bus0=fuel_nodes.loc[nodes, "nodes"].values,
                    bus1=nodes,
                    bus2=nodes + " urban central heat",
                    bus3="co2 atmosphere",
                    carrier=f"urban central {fuel} CHP",
                    p_nom_extendable=True,
                    capital_cost=costs.at["central gas CHP", "capital_cost"]
                    * costs.at["central gas CHP", "efficiency"],
                    marginal_cost=costs.at["central gas CHP", "VOM"]
                    * costs.at["central gas CHP", "efficiency"],  # NB: VOM is per MWel
                    efficiency=costs.at["central gas CHP", "efficiency"],
                    efficiency2=costs.at["central gas CHP", "efficiency"]
                    / costs.at["central gas CHP", "c_b"],
                    efficiency3=costs.at[fuel, "CO2 intensity"],
                    lifetime=costs.at["central gas CHP", "lifetime"],
                )

                n.add(
                    "Link",
                    nodes + f" urban central {fuel} CHP CC",
                    bus0=fuel_nodes.loc[nodes, "nodes"].values,
                    bus1=nodes,
                    bus2=nodes + " urban central heat",
                    bus3="co2 atmosphere",
                    bus4=spatial.co2.df.loc[nodes, "nodes"].values,
                    carrier=f"urban central {fuel} CHP CC",
                    p_nom_extendable=True,
                    capital_cost=costs.at["central gas CHP", "capital_cost"]
                    * costs.at["central gas CHP", "efficiency"]
                    + costs.at["biomass CHP capture", "capital_cost"]
                    * costs.at[fuel, "CO2 intensity"],
                    marginal_cost=costs.at["central gas CHP", "VOM"]
                    * costs.at["central gas CHP", "efficiency"],  # NB: VOM is per MWel
                    efficiency=costs.at["central gas CHP", "efficiency"]
                    - costs.at[fuel, "CO2 intensity"]
                    * (
                        costs.at["biomass CHP capture", "electricity-input"]
                        + costs.at[
                            "biomass CHP capture", "compression-electricity-input"
                        ]
                    ),
                    efficiency2=costs.at["central gas CHP", "efficiency"]
                    / costs.at["central gas CHP", "c_b"]
                    + costs.at[fuel, "CO2 intensity"]
                    * (
                        costs.at["biomass CHP capture", "heat-output"]
                        + costs.at["biomass CHP capture", "compression-heat-output"]
                        - costs.at["biomass CHP capture", "heat-input"]
                    ),
                    efficiency3=costs.at[fuel, "CO2 intensity"]
                    * (1 - costs.at["biomass CHP capture", "capture_rate"]),
                    efficiency4=costs.at[fuel, "CO2 intensity"]
                    * costs.at["biomass CHP capture", "capture_rate"],
                    lifetime=costs.at["central gas CHP", "lifetime"],
                )

        if (
            options["chp"]["enable"]
            and options["chp"]["micro_chp"]
            and heat_system.value != "urban central"
        ):
            n.add(
                "Link",
                nodes + f" {heat_system} micro gas CHP",
                p_nom_extendable=True,
                bus0=spatial.gas.df.loc[nodes, "nodes"].values,
                bus1=nodes,
                bus2=nodes + f" {heat_system} heat",
                bus3="co2 atmosphere",
                carrier=heat_system.value + " micro gas CHP",
                efficiency=costs.at["micro CHP", "efficiency"],
                efficiency2=costs.at["micro CHP", "efficiency-heat"],
                efficiency3=costs.at["gas", "CO2 intensity"],
                capital_cost=costs.at["micro CHP", "capital_cost"],
                lifetime=costs.at["micro CHP", "lifetime"],
            )

    if options["retrofitting"]["retro_endogen"]:
        logger.info("Add retrofitting endogenously")

        # retrofitting data 'retro_data' with 'costs' [EUR/m^2] and heat
        # demand 'dE' [per unit of original heat demand] for each country and
        # different retrofitting strengths [additional insulation thickness in m]
        retro_data = pd.read_csv(
            retro_cost_file,
            index_col=[0, 1],
            skipinitialspace=True,
            header=[0, 1],
        )
        # heated floor area [10^6 * m^2] per country
        floor_area_file = pd.read_csv(floor_area_file, index_col=[0, 1])

        n.add("Carrier", "retrofitting")

        # share of space heat demand 'w_space' of total heat demand
        w_space = {}
        for sector in sectors:
            w_space[sector] = heat_demand[sector + " space"] / (
                heat_demand[sector + " space"] + heat_demand[sector + " water"]
            )
        w_space["tot"] = (
            heat_demand["services space"] + heat_demand["residential space"]
        ) / heat_demand.T.groupby(level=[1]).sum().T

        for name in n.loads[
            n.loads.carrier.isin([str(x) + " heat" for x in HeatSystem])
        ].index:
            node = n.buses.loc[name, "location"]
            ct = pop_layout.loc[node, "ct"]

            # weighting 'f' depending on the size of the population at the node
            if "urban central" in name:
                f = dist_fraction[node]
            elif "urban decentral" in name:
                f = urban_fraction[node] - dist_fraction[node]
            else:
                f = 1 - urban_fraction[node]
            if f == 0:
                continue
            # get sector name ("residential"/"services"/or both "tot" for urban central)
            if "services" in name:
                sec = "services"
            elif "residential" in name:
                sec = "residential"
            elif "urban central" in name:
                sec = "tot"
            else:
                raise ValueError(f"Unknown sector in {name}")

            # get floor aread at node and region (urban/rural) in m^2
            floor_area_node = (
                pop_layout.loc[node].fraction * floor_area_file.loc[ct, "value"] * 10**6
            ).loc[sec] * f
            # total heat demand at node [MWh]
            demand = n.loads_t.p_set[name]

            # space heat demand at node [MWh]
            space_heat_demand = demand * w_space[sec][node]
            # normed time profile of space heat demand 'space_pu' (values between 0-1),
            # p_max_pu/p_min_pu of retrofitting generators
            space_pu = (
                (space_heat_demand / space_heat_demand.max())
                .to_frame(name=node)
                .fillna(0)
            )

            # minimum heat demand 'dE' after retrofitting in units of original heat demand (values between 0-1)
            dE = retro_data.loc[(ct, sec), ("dE")]
            # get additional energy savings 'dE_diff' between the different retrofitting strengths/generators at one node
            dE_diff = abs(dE.diff()).fillna(1 - dE.iloc[0])
            # convert costs Euro/m^2 -> Euro/MWh
            capital_cost = (
                retro_data.loc[(ct, sec), ("cost")]
                * floor_area_node
                / ((1 - dE) * space_heat_demand.max())
            )
            if space_heat_demand.max() == 0:
                capital_cost = capital_cost.apply(lambda b: 0 if b == np.inf else b)

            # number of possible retrofitting measures 'strengths' (set in list at config.yaml 'l_strength')
            # given in additional insulation thickness [m]
            # for each measure, a retrofitting generator is added at the node
            strengths = retro_data.columns.levels[1]

            # check that ambitious retrofitting has higher costs per MWh than moderate retrofitting
            if (capital_cost.diff() < 0).sum():
                logger.warning(f"Costs are not linear for {ct} {sec}")
                s = capital_cost[(capital_cost.diff() < 0)].index
                strengths = strengths.drop(s)

            # reindex normed time profile of space heat demand back to hourly resolution
            space_pu = space_pu.reindex(index=heat_demand.index).ffill()

            # add for each retrofitting strength a generator with heat generation profile following the profile of the heat demand
            for strength in strengths:
                node_name = " ".join(name.split(" ")[2::])
                n.add(
                    "Generator",
                    [node],
                    suffix=" retrofitting " + strength + " " + node_name,
                    bus=name,
                    carrier="retrofitting",
                    p_nom_extendable=True,
                    p_nom_max=dE_diff[strength]
                    * space_heat_demand.max(),  # maximum energy savings for this renovation strength
                    p_max_pu=space_pu,
                    p_min_pu=space_pu,
                    country=ct,
                    capital_cost=capital_cost[strength]
                    * options["retrofitting"]["cost_factor"],
                )


def add_methanol(
    n: pypsa.Network,
    costs: pd.DataFrame,
    options: dict,
    spatial: SimpleNamespace,
    pop_layout: pd.DataFrame,
) -> None:
    """
    Add methanol-related components to the network.

    Adds methanol infrastructure including production, conversion, and power
    generation facilities based on specified options. Components can include
    biomass-to-methanol plants (with and without carbon capture), methanol
    power plants, and methanol reforming facilities.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object to be modified
    costs : pd.DataFrame
        Technology cost assumptions with technologies as index and cost parameters
        as columns
    options : dict
        Configuration options containing at least:
        - methanol: dict with boolean flags for different methanol technologies
        - biomass: bool indicating if biomass technologies are enabled
    spatial : SimpleNamespace
        Spatial resolution and location-specific parameters for component placement
    pop_layout : pd.DataFrame
        Population data per node used for methanol power plant placement

    Returns
    -------
    None
        Modifies the network object in-place by adding methanol-related components

    Notes
    -----
    The function checks the following methanol options:
    - biomass_to_methanol: Enables biomass to methanol conversion
    - biomass_to_methanol_cc: Enables biomass to methanol with carbon capture
    - methanol_to_power: Enables methanol power plants
    - methanol_reforming: Enables methanol reforming
    - methanol_reforming_cc: Enables methanol reforming with carbon capture
    """
    methanol_options = options["methanol"]
    if not any(
        v if isinstance(v, bool) else any(v.values()) for v in methanol_options.values()
    ):
        return

    logger.info("Add methanol")
    add_carrier_buses(
        n=n,
        carrier="methanol",
        costs=costs,
        spatial=spatial,
        options=options,
    )

    if options["biomass"]:
        if methanol_options["biomass_to_methanol"]:
            add_biomass_to_methanol(n=n, costs=costs, spatial=spatial)

        if methanol_options["biomass_to_methanol_cc"]:
            add_biomass_to_methanol_cc(n=n, costs=costs, spatial=spatial)

    if methanol_options["methanol_to_power"]:
        add_methanol_to_power(
            n=n,
            costs=costs,
            pop_layout=pop_layout,
            spatial=spatial,
            options=options,
            types=methanol_options["methanol_to_power"],
        )

    if methanol_options["methanol_reforming"]:
        add_methanol_reforming(n=n, costs=costs, spatial=spatial)

    if methanol_options["methanol_reforming_cc"]:
        add_methanol_reforming_cc(n=n, costs=costs, spatial=spatial, options=options)


def add_biomass(
    n,
    costs,
    options,
    spatial,
    cf_industry,
    pop_layout,
    biomass_potentials_file,
    nhours,
    investment_year,
    biomass_transport_costs_file=None,
    nyears=1,
):
    """
    Add biomass-related components to the PyPSA network.

    This function adds various biomass-related components including biogas,
    solid biomass, municipal solid waste, biomass transport, and different
    biomass conversion technologies (CHP, boilers, BtL, BioSNG, etc.).

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object
    costs : pd.DataFrame
        DataFrame containing technology cost assumptions
    options : dict
        Dictionary of configuration options including keys like:
        - gas_network : bool
        - biomass_transport : bool
        - biomass_spatial : bool
        - municipal_solid_waste : bool
        - biomass_to_liquid : bool
        - etc.
    spatial : object
        Object containing spatial information about different carriers (gas, biomass, etc.)
    cf_industry : dict
        Dictionary containing industrial sector configuration
    pop_layout : pd.DataFrame
        DataFrame containing population layout information
    biomass_potentials_file : str
        Path to CSV file containing biomass potentials data
    biomass_transport_costs_file : str, optional
        Path to CSV file containing biomass transport costs data.
        Required if biomass_transport or biomass_spatial options are True.
    nhours : int
        Number of hours in the simulation period
    investment_year : int
        Year for which investment costs should be considered
    nyears : float
        Number of years for which to scale the biomass potentials.

    Returns
    -------
    None
        The function modifies the network object in-place by adding
        biomass-related components.

    Notes
    -----
    The function adds various types of biomass-related components depending
    on the options provided, including:
    - Biogas and solid biomass generators
    - Municipal solid waste if enabled
    - Biomass transport infrastructure
    - Biomass conversion technologies (CHP, boilers, BtL, BioSNG)
    - Carbon capture options for different processes
    """
    logger.info("Add biomass")

    biomass_potentials = pd.read_csv(biomass_potentials_file, index_col=0) * nyears

    # need to aggregate potentials if gas not nodally resolved
    if options["gas_network"]:
        biogas_potentials_spatial = biomass_potentials["biogas"].rename(
            index=lambda x: x + " biogas"
        )
        unsustainable_biogas_potentials_spatial = biomass_potentials[
            "unsustainable biogas"
        ].rename(index=lambda x: x + " biogas")
    else:
        biogas_potentials_spatial = biomass_potentials["biogas"].sum()
        unsustainable_biogas_potentials_spatial = biomass_potentials[
            "unsustainable biogas"
        ].sum()

    if options.get("biomass_spatial", options["biomass_transport"]):
        solid_biomass_potentials_spatial = biomass_potentials["solid biomass"].rename(
            index=lambda x: x + " solid biomass"
        )
        msw_biomass_potentials_spatial = biomass_potentials[
            "municipal solid waste"
        ].rename(index=lambda x: x + " municipal solid waste")
        unsustainable_solid_biomass_potentials_spatial = biomass_potentials[
            "unsustainable solid biomass"
        ].rename(index=lambda x: x + " unsustainable solid biomass")
        unsustainable_liquid_biofuel_potentials_spatial = biomass_potentials[
            "unsustainable bioliquids"
        ].rename(index=lambda x: x + " unsustainable bioliquids")

    else:
        solid_biomass_potentials_spatial = biomass_potentials["solid biomass"].sum()
        msw_biomass_potentials_spatial = biomass_potentials[
            "municipal solid waste"
        ].sum()
        unsustainable_solid_biomass_potentials_spatial = biomass_potentials[
            "unsustainable solid biomass"
        ].sum()
        unsustainable_liquid_biofuel_potentials_spatial = biomass_potentials[
            "unsustainable bioliquids"
        ].sum()

    n.add("Carrier", "biogas")
    n.add("Carrier", "solid biomass")

    if (
        options["municipal_solid_waste"]
        and not options["industry"]
        and not (cf_industry["waste_to_energy"] or cf_industry["waste_to_energy_cc"])
    ):
        logger.warning(
            "Flag municipal_solid_waste can be only used with industry "
            "sector waste to energy."
            "Setting municipal_solid_waste=False."
        )
        options["municipal_solid_waste"] = False

    if options["municipal_solid_waste"]:
        n.add("Carrier", "municipal solid waste")

        n.add(
            "Bus",
            spatial.msw.nodes,
            location=spatial.msw.locations,
            carrier="municipal solid waste",
        )

        n.add(
            "Generator",
            spatial.msw.nodes,
            bus=spatial.msw.nodes,
            carrier="municipal solid waste",
            p_nom=msw_biomass_potentials_spatial,
            marginal_cost=0,  # costs.at["municipal solid waste", "fuel"],
            e_sum_min=msw_biomass_potentials_spatial,
            e_sum_max=msw_biomass_potentials_spatial,
        )

    n.add(
        "Bus",
        spatial.gas.biogas,
        location=spatial.gas.locations,
        carrier="biogas",
        unit="MWh_LHV",
    )

    n.add(
        "Bus",
        spatial.biomass.nodes,
        location=spatial.biomass.locations,
        carrier="solid biomass",
        unit="MWh_LHV",
    )

    e_sum_min_biogas = (
        biogas_potentials_spatial if options["force_biogas_potential"] else 0
    )
    if options["force_biogas_potential"]:
        logger.info("Force biogas potential to be used.")

    n.add(
        "Generator",
        spatial.gas.biogas,
        bus=spatial.gas.biogas,
        carrier="biogas",
        p_nom=biogas_potentials_spatial,
        marginal_cost=costs.at["biogas", "fuel"],
        e_sum_min=e_sum_min_biogas,
        e_sum_max=biogas_potentials_spatial,
    )

    e_sum_min_biomass = (
        solid_biomass_potentials_spatial if options["force_biomass_potential"] else 0
    )
    if options["force_biomass_potential"]:
        logger.info("Force biomass potential to be used.")

    n.add(
        "Generator",
        spatial.biomass.nodes,
        bus=spatial.biomass.nodes,
        carrier="solid biomass",
        p_nom=solid_biomass_potentials_spatial,
        marginal_cost=costs.at["solid biomass", "fuel"],
        e_sum_min=e_sum_min_biomass,
        e_sum_max=solid_biomass_potentials_spatial,
    )

    if options["biomass_final_demand"] and not options["biomass_spatial"]:
        logger.info("Adding final energy demand for biomass.")
        # convert from TWh to MW
        p_set = (
            get(options["biomass_final_demand"], investment_year)
            * (
                options["eu27_to_model_scope"]["solid biomass"][investment_year]
                if options["eu27_to_model_scope"]
                else 1
            )
            * nyears
            / nhours
            * 1e6
        )
        n.add(
            "Load",
            spatial.biomass.nodes,
            suffix=" final energy demand",
            bus=spatial.biomass.nodes,
            carrier="biomass final energy demand",
            p_set=p_set,
        )

    if options["solid_biomass_import"].get("enable", False):
        biomass_import_price = options["solid_biomass_import"]["price"]
        # convert TWh in MWh
        biomass_import_max_amount = (
            options["solid_biomass_import"]["max_amount"] * 1e6 * nyears
        )
        biomass_import_upstream_emissions = options["solid_biomass_import"][
            "upstream_emissions_factor"
        ]

        logger.info(
            "Adding biomass import with cost %.2f EUR/MWh, a limit of %.2f TWh, and embedded emissions of %.2f%%",
            biomass_import_price,
            options["solid_biomass_import"]["max_amount"],
            biomass_import_upstream_emissions * 100,
        )

        n.add("Carrier", "solid biomass import")

        n.add(
            "Bus",
            ["EU solid biomass import"],
            location="EU",
            carrier="solid biomass import",
        )

        n.add(
            "Store",
            ["solid biomass import"],
            bus=["EU solid biomass import"],
            carrier="solid biomass import",
            e_nom=biomass_import_max_amount,
            marginal_cost=biomass_import_price,
            e_initial=biomass_import_max_amount,
        )

        n.add(
            "Link",
            spatial.biomass.nodes,
            suffix=" solid biomass import",
            bus0=["EU solid biomass import"],
            bus1=spatial.biomass.nodes,
            bus2="co2 atmosphere",
            carrier="solid biomass import",
            efficiency=1.0,
            efficiency2=biomass_import_upstream_emissions
            * costs.at["solid biomass", "CO2 intensity"],
            p_nom_extendable=True,
        )

    if biomass_potentials.filter(like="unsustainable").sum().sum() > 0:
        n.add(
            "Generator",
            spatial.gas.biogas,
            suffix=" unsustainable",
            bus=spatial.gas.biogas,
            carrier="unsustainable biogas",
            p_nom=unsustainable_biogas_potentials_spatial,
            p_nom_extendable=False,
            marginal_cost=costs.at["biogas", "fuel"],
            e_sum_min=unsustainable_biogas_potentials_spatial,
            e_sum_max=unsustainable_biogas_potentials_spatial,
        )

        n.add(
            "Generator",
            spatial.biomass.nodes_unsustainable,
            bus=spatial.biomass.nodes,
            carrier="unsustainable solid biomass",
            p_nom=unsustainable_solid_biomass_potentials_spatial,
            p_nom_extendable=False,
            marginal_cost=costs.at["fuelwood", "fuel"],
            e_sum_min=unsustainable_solid_biomass_potentials_spatial,
            e_sum_max=unsustainable_solid_biomass_potentials_spatial,
        )

        n.add(
            "Bus",
            spatial.biomass.bioliquids,
            location=spatial.biomass.locations,
            carrier="unsustainable bioliquids",
            unit="MWh_LHV",
        )

        n.add(
            "Generator",
            spatial.biomass.bioliquids,
            bus=spatial.biomass.bioliquids,
            carrier="unsustainable bioliquids",
            p_nom=unsustainable_liquid_biofuel_potentials_spatial,
            p_nom_extendable=False,
            marginal_cost=costs.at["biodiesel crops", "fuel"],
            e_sum_min=unsustainable_liquid_biofuel_potentials_spatial,
            e_sum_max=unsustainable_liquid_biofuel_potentials_spatial,
        )

        add_carrier_buses(
            n,
            carrier="oil",
            costs=costs,
            spatial=spatial,
            options=options,
            cf_industry=cf_industry,
        )

        n.add(
            "Link",
            spatial.biomass.bioliquids,
            bus0=spatial.biomass.bioliquids,
            bus1=spatial.oil.nodes,
            bus2="co2 atmosphere",
            carrier="unsustainable bioliquids",
            efficiency=1,
            efficiency2=-costs.at["oil", "CO2 intensity"],
            p_nom=unsustainable_liquid_biofuel_potentials_spatial,
            marginal_cost=costs.at["BtL", "VOM"],
        )

    if options["biogas_upgrading"]:
        n.add(
            "Link",
            spatial.gas.biogas_to_gas,
            bus0=spatial.gas.biogas,
            bus1=spatial.gas.nodes,
            bus2="co2 atmosphere",
            carrier="biogas to gas",
            capital_cost=costs.at["biogas", "capital_cost"]
            + costs.at["biogas upgrading", "capital_cost"],
            marginal_cost=costs.at["biogas", "efficiency"]
            * costs.at["biogas upgrading", "VOM"],  # NB: VOM is per MWh output
            efficiency=costs.at["biogas", "efficiency"],
            efficiency2=-costs.at["gas", "CO2 intensity"],
            p_nom_extendable=True,
            lifetime=costs.at["biogas", "lifetime"],
        )

    if options["biogas_upgrading_cc"]:
        # Assuming for costs that the CO2 from upgrading is pure, such as in amine scrubbing. I.e., with and without CC is
        # equivalent. Adding biomass CHP capture because biogas is often small-scale and decentral so further
        # from e.g. CO2 grid or buyers. This is a proxy for the added cost for e.g. a raw biogas pipeline to a central upgrading facility
        n.add(
            "Link",
            spatial.gas.biogas_to_gas_cc,
            bus0=spatial.gas.biogas,
            bus1=spatial.gas.nodes,
            bus2=spatial.co2.nodes,
            bus3="co2 atmosphere",
            carrier="biogas to gas CC",
            capital_cost=costs.at["biogas CC", "capital_cost"]
            + costs.at["biogas upgrading", "capital_cost"]
            + costs.at["biomass CHP capture", "capital_cost"]
            * costs.at["biogas CC", "CO2 stored"],
            marginal_cost=costs.at["biogas CC", "VOM"]
            * costs.at["biogas CC", "efficiency"]
            + costs.at["biogas upgrading", "VOM"]
            * costs.at["biogas", "efficiency"],  # NB: VOM is per MWh output
            efficiency=costs.at["biogas CC", "efficiency"],
            efficiency2=costs.at["biogas CC", "CO2 stored"]
            * costs.at["biogas CC", "capture rate"],
            efficiency3=-costs.at["gas", "CO2 intensity"]
            - costs.at["biogas CC", "CO2 stored"]
            * costs.at["biogas CC", "capture rate"],
            p_nom_extendable=True,
            lifetime=costs.at["biogas CC", "lifetime"],
        )

    if options["biomass_transport"]:
        # add biomass transport
        transport_costs = pd.read_csv(biomass_transport_costs_file, index_col=0)
        transport_costs = transport_costs.squeeze()
        biomass_transport = create_network_topology(
            n, "biomass transport ", bidirectional=False
        )

        # costs
        bus0_costs = biomass_transport.bus0.apply(lambda x: transport_costs[x[:2]])
        bus1_costs = biomass_transport.bus1.apply(lambda x: transport_costs[x[:2]])
        biomass_transport["costs"] = pd.concat([bus0_costs, bus1_costs], axis=1).mean(
            axis=1
        )

        n.add(
            "Link",
            biomass_transport.index,
            bus0=biomass_transport.bus0 + " solid biomass",
            bus1=biomass_transport.bus1 + " solid biomass",
            p_nom_extendable=False,
            p_nom=5e4,
            length=biomass_transport.length.values,
            marginal_cost=biomass_transport.costs * biomass_transport.length.values,
            carrier="solid biomass transport",
        )

        if options["municipal_solid_waste"]:
            n.add(
                "Link",
                biomass_transport.index + " municipal solid waste",
                bus0=biomass_transport.bus0.values + " municipal solid waste",
                bus1=biomass_transport.bus1.values + " municipal solid waste",
                p_nom_extendable=False,
                p_nom=5e4,
                length=biomass_transport.length.values,
                marginal_cost=(
                    biomass_transport.costs * biomass_transport.length
                ).values,
                carrier="municipal solid waste transport",
            )

    elif options["biomass_spatial"]:
        # add artificial biomass generators at nodes which include transport costs
        transport_costs = pd.read_csv(biomass_transport_costs_file, index_col=0)
        transport_costs = transport_costs.squeeze()
        bus_transport_costs = spatial.biomass.nodes.to_series().apply(
            lambda x: transport_costs[x[:2]]
        )
        average_distance = 200  # km #TODO: validate this assumption

        n.add(
            "Generator",
            spatial.biomass.nodes,
            suffix=" transported",
            bus=spatial.biomass.nodes,
            carrier="solid biomass",
            p_nom=10000,
            marginal_cost=costs.at["solid biomass", "fuel"]
            + bus_transport_costs * average_distance,
        )
        n.add(
            "GlobalConstraint",
            "biomass limit",
            carrier_attribute="solid biomass",
            sense="<=",
            constant=biomass_potentials["solid biomass"].sum(),
            type="operational_limit",
        )
        if biomass_potentials["unsustainable solid biomass"].sum() > 0:
            n.add(
                "Generator",
                spatial.biomass.nodes_unsustainable,
                suffix=" transported",
                bus=spatial.biomass.nodes,
                carrier="unsustainable solid biomass",
                p_nom=10000,
                marginal_cost=costs.at["fuelwood", "fuel"]
                + bus_transport_costs.rename(
                    dict(
                        zip(spatial.biomass.nodes, spatial.biomass.nodes_unsustainable)
                    )
                )
                * average_distance,
            )
            # Set e_sum_min to 0 to allow for the faux biomass transport
            n.generators.loc[
                n.generators.carrier == "unsustainable solid biomass", "e_sum_min"
            ] = 0

            n.add(
                "GlobalConstraint",
                "unsustainable biomass limit",
                carrier_attribute="unsustainable solid biomass",
                sense="==",
                constant=biomass_potentials["unsustainable solid biomass"].sum(),
                type="operational_limit",
            )

        if options["municipal_solid_waste"]:
            # Add municipal solid waste
            n.add(
                "Generator",
                spatial.msw.nodes,
                suffix=" transported",
                bus=spatial.msw.nodes,
                carrier="municipal solid waste",
                p_nom=10000,
                marginal_cost=0  # costs.at["municipal solid waste", "fuel"]
                + bus_transport_costs.rename(
                    dict(zip(spatial.biomass.nodes, spatial.msw.nodes))
                )
                * average_distance,
            )
            n.generators.loc[
                n.generators.carrier == "municipal solid waste", "e_sum_min"
            ] = 0
            n.add(
                "GlobalConstraint",
                "msw limit",
                carrier_attribute="municipal solid waste",
                sense="==",
                constant=biomass_potentials["municipal solid waste"].sum(),
                type="operational_limit",
            )

    # AC buses with district heating
    urban_central = n.buses.index[n.buses.carrier == "urban central heat"]
    if (
        not urban_central.empty
        and options["chp"]["enable"]
        and ("solid biomass" in options["chp"]["fuel"])
    ):
        urban_central = urban_central.str[: -len(" urban central heat")]

        key = "central solid biomass CHP"

        n.add(
            "Link",
            urban_central + " urban central solid biomass CHP",
            bus0=spatial.biomass.df.loc[urban_central, "nodes"].values,
            bus1=urban_central,
            bus2=urban_central + " urban central heat",
            carrier="urban central solid biomass CHP",
            p_nom_extendable=True,
            capital_cost=costs.at[key, "capital_cost"] * costs.at[key, "efficiency"],
            marginal_cost=costs.at[key, "VOM"]
            * costs.at[key, "efficiency"],  # NB: VOM is per MWel
            efficiency=costs.at[key, "efficiency"],
            efficiency2=costs.at[key, "efficiency-heat"],
            lifetime=costs.at[key, "lifetime"],
        )

        n.add(
            "Link",
            urban_central + " urban central solid biomass CHP CC",
            bus0=spatial.biomass.df.loc[urban_central, "nodes"].values,
            bus1=urban_central,
            bus2=urban_central + " urban central heat",
            bus3="co2 atmosphere",
            bus4=spatial.co2.df.loc[urban_central, "nodes"].values,
            carrier="urban central solid biomass CHP CC",
            p_nom_extendable=True,
            capital_cost=costs.at[key + " CC", "capital_cost"]
            * costs.at[key + " CC", "efficiency"]
            + costs.at["biomass CHP capture", "capital_cost"]
            * costs.at["solid biomass", "CO2 intensity"],
            marginal_cost=costs.at[key + " CC", "efficiency"]
            * costs.at[key + " CC", "VOM"],  # NB: VOM is per MWel
            efficiency=costs.at[key + " CC", "efficiency"]
            - costs.at["solid biomass", "CO2 intensity"]
            * (
                costs.at["biomass CHP capture", "electricity-input"]
                + costs.at["biomass CHP capture", "compression-electricity-input"]
            ),
            efficiency2=costs.at[key + " CC", "efficiency-heat"],
            efficiency3=-costs.at["solid biomass", "CO2 intensity"]
            * costs.at["biomass CHP capture", "capture_rate"],
            efficiency4=costs.at["solid biomass", "CO2 intensity"]
            * costs.at["biomass CHP capture", "capture_rate"],
            lifetime=costs.at[key + " CC", "lifetime"],
        )

    if options["biomass_boiler"]:
        # TODO: Add surcharge for pellets
        nodes = pop_layout.index
        for name in [
            "residential rural",
            "services rural",
            "residential urban decentral",
            "services urban decentral",
        ]:
            n.add(
                "Link",
                nodes + f" {name} biomass boiler",
                p_nom_extendable=True,
                bus0=spatial.biomass.df.loc[nodes, "nodes"].values,
                bus1=nodes + f" {name} heat",
                carrier=name + " biomass boiler",
                efficiency=costs.at["biomass boiler", "efficiency"],
                capital_cost=costs.at["biomass boiler", "efficiency"]
                * costs.at["biomass boiler", "capital_cost"]
                * options["overdimension_heat_generators"][
                    HeatSystem(name).central_or_decentral
                ],
                marginal_cost=costs.at["biomass boiler", "pelletizing cost"],
                lifetime=costs.at["biomass boiler", "lifetime"],
            )

    # Solid biomass to liquid fuel
    if options["biomass_to_liquid"]:
        add_carrier_buses(
            n,
            carrier="oil",
            costs=costs,
            spatial=spatial,
            options=options,
            cf_industry=cf_industry,
        )
        n.add(
            "Link",
            spatial.biomass.nodes,
            suffix=" biomass to liquid",
            bus0=spatial.biomass.nodes,
            bus1=spatial.oil.nodes,
            bus2="co2 atmosphere",
            carrier="biomass to liquid",
            lifetime=np.inf,
            efficiency=costs.at["BtL", "efficiency"],
            efficiency2=-costs.at["solid biomass", "CO2 intensity"]
            + costs.at["BtL", "CO2 stored"],
            p_nom_extendable=True,
            capital_cost=costs.at["BtL", "capital_cost"]
            * costs.at["BtL", "efficiency"],
            marginal_cost=costs.at["BtL", "VOM"] * costs.at["BtL", "efficiency"],
        )

    # Solid biomass to liquid fuel with carbon capture
    if options["biomass_to_liquid_cc"]:
        add_carrier_buses(
            n,
            carrier="oil",
            costs=costs,
            spatial=spatial,
            options=options,
            cf_industry=cf_industry,
        )
        # Assuming that acid gas removal (incl. CO2) from syngas i performed with Rectisol
        # process (Methanol) and that electricity demand for this is included in the base process
        n.add(
            "Link",
            spatial.biomass.nodes,
            suffix=" biomass to liquid CC",
            bus0=spatial.biomass.nodes,
            bus1=spatial.oil.nodes,
            bus2="co2 atmosphere",
            bus3=spatial.co2.nodes,
            carrier="biomass to liquid CC",
            lifetime=np.inf,
            efficiency=costs.at["BtL", "efficiency"],
            efficiency2=-costs.at["solid biomass", "CO2 intensity"]
            + costs.at["BtL", "CO2 stored"] * (1 - costs.at["BtL", "capture rate"]),
            efficiency3=costs.at["BtL", "CO2 stored"] * costs.at["BtL", "capture rate"],
            p_nom_extendable=True,
            capital_cost=costs.at["BtL", "capital_cost"] * costs.at["BtL", "efficiency"]
            + costs.at["biomass CHP capture", "capital_cost"]
            * costs.at["BtL", "CO2 stored"],
            marginal_cost=costs.at["BtL", "VOM"] * costs.at["BtL", "efficiency"],
        )

    # Electrobiofuels (BtL with hydrogen addition to make more use of biogenic carbon).
    # Combination of efuels and biomass to liquid, both based on Fischer-Tropsch.
    # Experimental version - use with caution
    if options["electrobiofuels"]:
        add_carrier_buses(
            n,
            carrier="oil",
            costs=costs,
            spatial=spatial,
            options=options,
            cf_industry=cf_industry,
        )
        efuel_scale_factor = costs.at["BtL", "C stored"]
        name = (
            pd.Index(spatial.biomass.nodes)
            + " "
            + pd.Index(spatial.h2.nodes.str.replace(" H2", ""))
        )
        n.add(
            "Link",
            name,
            suffix=" electrobiofuels",
            bus0=spatial.biomass.nodes,
            bus1=spatial.oil.nodes,
            bus2=spatial.h2.nodes,
            bus3="co2 atmosphere",
            carrier="electrobiofuels",
            lifetime=costs.at["electrobiofuels", "lifetime"],
            efficiency=costs.at["electrobiofuels", "efficiency-biomass"],
            efficiency2=-costs.at["electrobiofuels", "efficiency-biomass"]
            / costs.at["electrobiofuels", "efficiency-hydrogen"],
            efficiency3=-costs.at["solid biomass", "CO2 intensity"]
            + costs.at["BtL", "CO2 stored"]
            * (1 - costs.at["Fischer-Tropsch", "capture rate"]),
            p_nom_extendable=True,
            capital_cost=costs.at["BtL", "capital_cost"] * costs.at["BtL", "efficiency"]
            + efuel_scale_factor
            * costs.at["Fischer-Tropsch", "capital_cost"]
            * costs.at["Fischer-Tropsch", "efficiency"],
            marginal_cost=costs.at["BtL", "VOM"] * costs.at["BtL", "efficiency"]
            + efuel_scale_factor
            * costs.at["Fischer-Tropsch", "VOM"]
            * costs.at["Fischer-Tropsch", "efficiency"],
        )

    # BioSNG from solid biomass
    if options["biosng"]:
        n.add(
            "Link",
            spatial.biomass.nodes,
            suffix=" solid biomass to gas",
            bus0=spatial.biomass.nodes,
            bus1=spatial.gas.nodes,
            bus3="co2 atmosphere",
            carrier="BioSNG",
            lifetime=costs.at["BioSNG", "lifetime"],
            efficiency=costs.at["BioSNG", "efficiency"],
            efficiency3=-costs.at["solid biomass", "CO2 intensity"]
            + costs.at["BioSNG", "CO2 stored"],
            p_nom_extendable=True,
            capital_cost=costs.at["BioSNG", "capital_cost"]
            * costs.at["BioSNG", "efficiency"],
            marginal_cost=costs.at["BioSNG", "VOM"] * costs.at["BioSNG", "efficiency"],
        )

    # BioSNG from solid biomass with carbon capture
    if options["biosng_cc"]:
        # Assuming that acid gas removal (incl. CO2) from syngas i performed with Rectisol
        # process (Methanol) and that electricity demand for this is included in the base process
        n.add(
            "Link",
            spatial.biomass.nodes,
            suffix=" solid biomass to gas CC",
            bus0=spatial.biomass.nodes,
            bus1=spatial.gas.nodes,
            bus2=spatial.co2.nodes,
            bus3="co2 atmosphere",
            carrier="BioSNG CC",
            lifetime=costs.at["BioSNG", "lifetime"],
            efficiency=costs.at["BioSNG", "efficiency"],
            efficiency2=costs.at["BioSNG", "CO2 stored"]
            * costs.at["BioSNG", "capture rate"],
            efficiency3=-costs.at["solid biomass", "CO2 intensity"]
            + costs.at["BioSNG", "CO2 stored"]
            * (1 - costs.at["BioSNG", "capture rate"]),
            p_nom_extendable=True,
            capital_cost=costs.at["BioSNG", "capital_cost"]
            * costs.at["BioSNG", "efficiency"]
            + costs.at["biomass CHP capture", "capital_cost"]
            * costs.at["BioSNG", "CO2 stored"],
            marginal_cost=costs.at["BioSNG", "VOM"] * costs.at["BioSNG", "efficiency"],
        )

    if options["bioH2"]:
        name = (
            pd.Index(spatial.biomass.nodes)
            + " "
            + pd.Index(spatial.h2.nodes.str.replace(" H2", ""))
        )
        n.add(
            "Link",
            name,
            suffix=" solid biomass to hydrogen CC",
            bus0=spatial.biomass.nodes,
            bus1=spatial.h2.nodes,
            bus2=spatial.co2.nodes,
            bus3="co2 atmosphere",
            carrier="solid biomass to hydrogen",
            efficiency=costs.at["solid biomass to hydrogen", "efficiency"],
            efficiency2=costs.at["solid biomass", "CO2 intensity"]
            * options["cc_fraction"],
            efficiency3=-costs.at["solid biomass", "CO2 intensity"]
            * options["cc_fraction"],
            p_nom_extendable=True,
            capital_cost=costs.at["solid biomass to hydrogen", "capital_cost"]
            * costs.at["solid biomass to hydrogen", "efficiency"]
            + costs.at["biomass CHP capture", "capital_cost"]
            * costs.at["solid biomass", "CO2 intensity"],
            marginal_cost=0.0,
            lifetime=25,  # TODO: add value to technology-data
        )


def add_industry(
    n: pypsa.Network,
    costs: pd.DataFrame,
    industrial_demand_file: str,
    pop_layout: pd.DataFrame,
    pop_weighted_energy_totals: pd.DataFrame,
    options: dict,
    spatial: SimpleNamespace,
    cf_industry: dict,
    investment_year: int,
):
    """
    Add industry and their corresponding carrier buses to the network.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object
    costs : pd.DataFrame
        Costs data including carbon capture, fuel costs, etc.
    industrial_demand_file : str
        Path to CSV file containing industrial demand data
    pop_layout : pd.DataFrame
        Population layout data with index of nodes
    pop_weighted_energy_totals : pd.DataFrame
        Population-weighted energy totals including aviation and navigation data
    options : dict
        Dictionary of configuration options including:
        - biomass_spatial
        - biomass_transport
        - gas_network
        - methanol configuration
        - regional_oil_demand
        - shipping shares (hydrogen, methanol, oil)
        - and others
    spatial : object
        Object containing spatial configuration for different carriers
        (biomass, gas, oil, methanol, etc.)
    cf_industry : dict
        Industry-specific configuration parameters
    investment_year : int
        Year for which investment costs should be considered

    Returns
    -------
    None
        The function modifies the network object in-place by adding
        industry-related components.

    Notes
    -----
    This function adds multiple components to the network including:
    - Industrial demand for various carriers
    - Shipping and aviation infrastructure
    - Carbon capture facilities
    - Heat systems
    - Process emission handling
    """
    logger.info("Add industrial demand")

    # Ensure the gas carrier bus exists before adding any gas-for-industry links.
    add_carrier_buses(
        n=n,
        carrier="gas",
        costs=costs,
        spatial=spatial,
        options=options,
        cf_industry=None,
    )

    # add oil buses for shipping, aviation and naptha for industry
    add_carrier_buses(
        n,
        carrier="oil",
        costs=costs,
        spatial=spatial,
        options=options,
        cf_industry=cf_industry,
    )
    add_carrier_buses(
        n,
        carrier="methanol",
        costs=costs,
        spatial=spatial,
        options=options,
        cf_industry=cf_industry,
    )

    nodes = pop_layout.index
    nhours = n.snapshot_weightings.generators.sum()
    nyears = nhours / 8760

    # 1e6 to convert TWh to MWh
    industrial_demand = pd.read_csv(industrial_demand_file, index_col=0) * 1e6 * nyears

    if not options["biomass"]:
        raise ValueError(
            "Industry demand includes solid biomass, but `sector.biomass` is disabled. "
            "Enable `sector: {biomass: true}` in config."
        )

    n.add(
        "Bus",
        spatial.biomass.industry,
        location=spatial.biomass.industry.locations,
        carrier="solid biomass for industry",
        unit="MWh_LHV",
    )

    p_set = (
        industrial_demand.loc[
            spatial.biomass.industry.locations, "solid biomass"
        ].rename(index=lambda x: x + " solid biomass for industry")
        / nhours
    )

    n.add(
        "Load",
        spatial.biomass.industry,
        bus=spatial.biomass.industry,
        carrier="solid biomass for industry",
        p_set=p_set,
    )

    n.add(
        "Link",
        spatial.biomass.industry,
        bus0=spatial.biomass.nodes,
        bus1=spatial.biomass.industry,
        carrier="solid biomass for industry",
        p_nom_extendable=True,
        efficiency=1.0,
    )

    ele_for_cc = costs.at["solid biomass", "CO2 intensity"] * (
        costs.at["cement capture", "electricity-input"]
        + costs.at["cement capture", "compression-electricity-input"]
    )

    n.add(
        "Link",
        spatial.biomass.industry_cc,
        bus0=spatial.biomass.nodes,
        bus1=spatial.biomass.industry,
        bus2="co2 atmosphere",
        bus3=spatial.co2.nodes,
        bus4=spatial.biomass.industry.locations,
        carrier="solid biomass for industry CC",
        p_nom_extendable=True,
        capital_cost=costs.at["cement capture", "capital_cost"]
        * costs.at["solid biomass", "CO2 intensity"]
        * options["cc_capital_cost_factor"]["biomass"],
        efficiency=0.9,  # TODO: make config option
        efficiency2=-costs.at["solid biomass", "CO2 intensity"]
        * costs.at["cement capture", "capture_rate"],
        efficiency3=costs.at["solid biomass", "CO2 intensity"]
        * costs.at["cement capture", "capture_rate"],
        efficiency4=-ele_for_cc,
        lifetime=costs.at["cement capture", "lifetime"],
    )

    n.add(
        "Bus",
        spatial.gas.industry,
        location=spatial.gas.industry.locations,
        carrier="gas for industry",
        unit="MWh_LHV",
    )

    gas_demand = industrial_demand.loc[nodes, "methane"] / nhours

    spatial_gas_demand = gas_demand.rename(index=lambda x: x + " gas for industry")

    n.add(
        "Load",
        spatial.gas.industry,
        bus=spatial.gas.industry,
        carrier="gas for industry",
        p_set=spatial_gas_demand,
    )

    n.add(
        "Link",
        spatial.gas.industry,
        bus0=spatial.gas.nodes,
        bus1=spatial.gas.industry,
        bus2="co2 atmosphere",
        carrier="gas for industry",
        p_nom_extendable=True,
        efficiency=1.0,
        efficiency2=costs.at["gas", "CO2 intensity"],
    )

    ele_for_cc = costs.at["gas", "CO2 intensity"] * (
        costs.at["cement capture", "electricity-input"]
        + costs.at["cement capture", "compression-electricity-input"]
    )
    n.add(
        "Link",
        spatial.gas.industry_cc,
        bus0=spatial.gas.nodes,
        bus1=spatial.gas.industry,
        bus2="co2 atmosphere",
        bus3=spatial.co2.nodes,
        bus4=spatial.gas.industry.locations,
        carrier="gas for industry CC",
        p_nom_extendable=True,
        capital_cost=costs.at["cement capture", "capital_cost"]
        * options["cc_capital_cost_factor"]["gas"]
        * costs.at["gas", "CO2 intensity"],
        efficiency=0.9,
        efficiency2=costs.at["gas", "CO2 intensity"]
        * (1 - costs.at["cement capture", "capture_rate"]),
        efficiency3=costs.at["gas", "CO2 intensity"]
        * costs.at["cement capture", "capture_rate"],
        efficiency4=-ele_for_cc,
        lifetime=costs.at["cement capture", "lifetime"],
    )

    if options["h2_topology_tyndp"]:
        zone_country_z2 = spatial.h2_tyndp.df.country.reindex(spatial.buses_h2_z2)
        country_to_bus_z2 = pd.Series(
            zone_country_z2.index, index=zone_country_z2.values
        )
        country_to_bus_z2 = country_to_bus_z2[~country_to_bus_z2.index.duplicated()]
        nodes_ind_h2 = pd.Index(pop_layout.ct.map(country_to_bus_z2))

    else:
        nodes_ind_h2 = nodes + " H2"

    # methanol for industry

    n.add(
        "Bus",
        spatial.methanol.industry,
        carrier="industry methanol",
        location=spatial.methanol.demand_locations,
        unit="MWh_LHV",
    )

    p_set_methanol = (
        industrial_demand["methanol"].rename(lambda x: x + " industry methanol")
        / nhours
    )

    if not options["methanol"]["regional_methanol_demand"]:
        p_set_methanol = p_set_methanol.sum()

    n.add(
        "Load",
        spatial.methanol.industry,
        bus=spatial.methanol.industry,
        carrier="industry methanol",
        p_set=p_set_methanol,
    )

    n.add(
        "Link",
        spatial.methanol.industry,
        bus0=spatial.methanol.nodes,
        bus1=spatial.methanol.industry,
        bus2="co2 atmosphere",
        carrier="industry methanol",
        p_nom_extendable=True,
        efficiency2=costs.at["methanolisation", "carbondioxide-input"],
    )

    # TODO Link properly Industry to H2 topology
    n.add(
        "Link",
        nodes + " methanolisation",  # TODO Improve this assumption
        bus0=nodes_ind_h2,  # TODO Improve this assumption
        bus1=spatial.methanol.nodes,
        bus2=nodes,
        bus3=spatial.co2.nodes,
        carrier="methanolisation",
        p_nom_extendable=True,
        p_min_pu=options["min_part_load_methanolisation"],
        capital_cost=costs.at["methanolisation", "capital_cost"]
        / costs.at["methanolisation", "hydrogen-input"],  # EUR/MW_H2/a
        marginal_cost=costs.at["methanolisation", "VOM"]
        / costs.at["methanolisation", "hydrogen-input"],
        lifetime=costs.at["methanolisation", "lifetime"],
        efficiency=1 / costs.at["methanolisation", "hydrogen-input"],
        efficiency2=-costs.at["methanolisation", "electricity-input"]
        / costs.at["methanolisation", "hydrogen-input"],
        efficiency3=-costs.at["methanolisation", "carbondioxide-input"]
        / costs.at["methanolisation", "hydrogen-input"],
    )

    if options["oil_boilers"]:
        nodes = pop_layout.index
        for heat_system in HeatSystem:
            if not heat_system == HeatSystem.URBAN_CENTRAL:
                n.add(
                    "Link",
                    nodes + f" {heat_system} oil boiler",
                    p_nom_extendable=True,
                    bus0=spatial.oil.nodes,
                    bus1=nodes + f" {heat_system} heat",
                    bus2="co2 atmosphere",
                    carrier=f"{heat_system} oil boiler",
                    efficiency=costs.at["decentral oil boiler", "efficiency"],
                    efficiency2=costs.at["oil", "CO2 intensity"],
                    capital_cost=costs.at["decentral oil boiler", "efficiency"]
                    * costs.at["decentral oil boiler", "capital_cost"]
                    * options["overdimension_heat_generators"][
                        heat_system.central_or_decentral
                    ],
                    lifetime=costs.at["decentral oil boiler", "lifetime"],
                )

    # TODO Link properly Industry to H2 topology
    buses_h2 = spatial.buses_h2_z2 if options["h2_topology_tyndp"] else nodes_ind_h2
    ft_name = buses_h2.str.replace(" H2 Z2", "").str.replace(" H2", "")
    n.add(
        "Link",
        ft_name + " Fischer-Tropsch",  # TODO Improve assumptions
        bus0=buses_h2,  # TODO Improve assumptions
        bus1=spatial.oil.nodes,
        bus2=spatial.co2.nodes,
        carrier="Fischer-Tropsch",
        efficiency=costs.at["Fischer-Tropsch", "efficiency"],
        capital_cost=costs.at["Fischer-Tropsch", "capital_cost"]
        * costs.at["Fischer-Tropsch", "efficiency"],  # EUR/MW_H2/a
        marginal_cost=costs.at["Fischer-Tropsch", "efficiency"]
        * costs.at["Fischer-Tropsch", "VOM"],
        efficiency2=-costs.at["oil", "CO2 intensity"]
        * costs.at["Fischer-Tropsch", "efficiency"],
        p_nom_extendable=True,
        p_min_pu=options["min_part_load_fischer_tropsch"],
        lifetime=costs.at["Fischer-Tropsch", "lifetime"],
    )

    # naphtha
    demand_factor = options["HVC_demand_factor"]
    if demand_factor != 1:
        logger.warning(f"Changing HVC demand by {demand_factor * 100 - 100:+.2f}%.")

    p_set_naphtha = (
        demand_factor
        * industrial_demand.loc[nodes, "naphtha"].rename(
            lambda x: x + " naphtha for industry"
        )
        / nhours
    )

    if not options["regional_oil_demand"]:
        p_set_naphtha = p_set_naphtha.sum()

    n.add(
        "Bus",
        spatial.oil.naphtha,
        location=spatial.oil.demand_locations,
        carrier="naphtha for industry",
        unit="MWh_LHV",
    )

    n.add(
        "Load",
        spatial.oil.naphtha,
        bus=spatial.oil.naphtha,
        carrier="naphtha for industry",
        p_set=p_set_naphtha,
    )
    # some CO2 from naphtha are process emissions from steam cracker
    # rest of CO2 released to atmosphere either in waste-to-energy or decay
    process_co2_per_naphtha = (
        industrial_demand.loc[nodes, "process emission from feedstock"].sum()
        / industrial_demand.loc[nodes, "naphtha"].sum()
    )
    # link to supply the naphtha for industry load
    n.add(
        "Link",
        spatial.oil.naphtha,
        bus0=spatial.oil.nodes,
        bus1=spatial.oil.naphtha,
        bus2=spatial.co2.process_emissions,
        carrier="naphtha for industry",
        p_nom_extendable=True,
        efficiency2=process_co2_per_naphtha,
    )

    non_sequestered = 1 - get(
        cf_industry["HVC_environment_sequestration_fraction"],
        investment_year,
    )
    # energetic efficiency from naphtha to HVC
    HVC_per_naphtha = (
        costs.at["oil", "CO2 intensity"] - process_co2_per_naphtha
    ) / costs.at["oil", "CO2 intensity"]

    # distribute HVC waste across population
    if len(spatial.oil.non_sequestered_hvc) == 1:
        HVC_potential = p_set_naphtha.sum() * nhours * non_sequestered * HVC_per_naphtha
    else:
        HVC_potential_sum = (
            p_set_naphtha.sum() * nhours * non_sequestered * HVC_per_naphtha
        )
        shares = pop_layout.total / pop_layout.total.sum()
        HVC_potential = shares.mul(HVC_potential_sum)
        HVC_potential.index = HVC_potential.index + " non-sequestered HVC"

    n.add("Carrier", "non-sequestered HVC")

    n.add(
        "Bus",
        spatial.oil.non_sequestered_hvc,
        location=spatial.oil.demand_locations,
        carrier="non-sequestered HVC",
        unit="MWh_LHV",
    )
    # add stores with population distributed potential - must be zero at the last step
    e_max_pu = pd.DataFrame(
        1, index=n.snapshots, columns=spatial.oil.non_sequestered_hvc
    )
    e_max_pu.iloc[-1, :] = 0

    n.add(
        "Store",
        spatial.oil.non_sequestered_hvc,
        bus=spatial.oil.non_sequestered_hvc,
        carrier="non-sequestered HVC",
        e_nom=HVC_potential,
        marginal_cost=0,
        e_initial=HVC_potential,
        e_max_pu=e_max_pu,
    )

    n.add(
        "Link",
        spatial.oil.demand_locations,
        suffix=" HVC to air",
        bus0=spatial.oil.non_sequestered_hvc,
        bus1="co2 atmosphere",
        carrier="HVC to air",
        p_nom_extendable=True,
        efficiency=costs.at["oil", "CO2 intensity"],
    )

    if cf_industry["waste_to_energy"] or cf_industry["waste_to_energy_cc"]:
        if options["biomass"] and options["municipal_solid_waste"]:
            n.add(
                "Link",
                spatial.msw.locations,
                bus0=spatial.msw.nodes,
                bus1=spatial.oil.non_sequestered_hvc,
                bus2="co2 atmosphere",
                carrier="municipal solid waste",
                p_nom_extendable=True,
                efficiency=1.0,
                efficiency2=-costs.at[
                    "oil", "CO2 intensity"
                ],  # because msw is co2 neutral and will be burned in waste CHP or decomposed as oil
            )

        if cf_industry["waste_to_energy"]:
            urban_central = spatial.nodes + " urban central heat"
            existing_urban_central = n.buses.index[
                n.buses.carrier == "urban central heat"
            ]
            urban_central_nodes = urban_central.map(
                lambda x: x if x in existing_urban_central else ""
            )
            n.add(
                "Link",
                spatial.nodes + " waste CHP",
                bus0=spatial.oil.non_sequestered_hvc,
                bus1=spatial.nodes,
                bus2=urban_central_nodes,
                bus3="co2 atmosphere",
                carrier="waste CHP",
                p_nom_extendable=True,
                capital_cost=costs.at["waste CHP", "capital_cost"]
                * costs.at["waste CHP", "efficiency"],
                marginal_cost=costs.at["waste CHP", "VOM"],
                efficiency=costs.at["waste CHP", "efficiency"],
                efficiency2=costs.at["waste CHP", "efficiency-heat"],
                efficiency3=costs.at["oil", "CO2 intensity"],
                lifetime=costs.at["waste CHP", "lifetime"],
            )

        if cf_industry["waste_to_energy_cc"]:
            n.add(
                "Link",
                spatial.nodes + " waste CHP CC",
                bus0=spatial.oil.non_sequestered_hvc,
                bus1=spatial.nodes,
                bus2=urban_central_nodes,
                bus3="co2 atmosphere",
                bus4=spatial.co2.nodes,
                carrier="waste CHP CC",
                p_nom_extendable=True,
                capital_cost=costs.at["waste CHP CC", "capital_cost"]
                * costs.at["waste CHP CC", "efficiency"]
                + costs.at["biomass CHP capture", "capital_cost"]
                * costs.at["oil", "CO2 intensity"],
                marginal_cost=costs.at["waste CHP CC", "VOM"],
                efficiency=costs.at["waste CHP CC", "efficiency"],
                efficiency2=costs.at["waste CHP CC", "efficiency-heat"],
                efficiency3=costs.at["oil", "CO2 intensity"]
                * (1 - options["cc_fraction"]),
                efficiency4=costs.at["oil", "CO2 intensity"] * options["cc_fraction"],
                lifetime=costs.at["waste CHP CC", "lifetime"],
            )

    if options["heating"]:
        # TODO simplify bus expression
        n.add(
            "Load",
            nodes,
            suffix=" low-temperature heat for industry",
            bus=[
                (
                    node + " urban central heat"
                    if node + " urban central heat" in n.buses.index
                    else node + " services urban decentral heat"
                )
                for node in nodes
            ],
            carrier="low-temperature heat for industry",
            p_set=industrial_demand.loc[nodes, "low-temperature heat"] / nhours,
        )

    # remove today's industrial electricity demand by scaling down total electricity demand
    for ct in n.buses.country.dropna().unique():
        # TODO map onto n.bus.country

        loads_i = n.loads.index[
            (n.loads.index.str[:2] == ct) & (n.loads.carrier == "electricity")
        ]
        if n.loads_t.p_set[loads_i].empty:
            continue
        factor = (
            1
            - industrial_demand.loc[loads_i, "current electricity"].sum()
            / n.loads_t.p_set[loads_i].sum().sum()
        )
        n.loads_t.p_set[loads_i] *= factor

    n.add(
        "Load",
        nodes,
        suffix=" industry electricity",
        bus=nodes,
        carrier="industry electricity",
        p_set=industrial_demand.loc[nodes, "electricity"] / nhours,
    )

    n.add(
        "Bus",
        spatial.co2.process_emissions,
        location=spatial.co2.locations,
        carrier="process emissions",
        unit="t_co2",
    )

    if options["co2_spatial"] or options["co2_network"]:
        p_set = (
            -industrial_demand.loc[nodes, "process emission"].rename(
                index=lambda x: x + " process emissions"
            )
            / nhours
        )
    else:
        p_set = -industrial_demand.loc[nodes, "process emission"].sum() / nhours

    n.add(
        "Load",
        spatial.co2.process_emissions,
        bus=spatial.co2.process_emissions,
        carrier="process emissions",
        p_set=p_set,
    )

    n.add(
        "Link",
        spatial.co2.process_emissions,
        bus0=spatial.co2.process_emissions,
        bus1="co2 atmosphere",
        carrier="process emissions",
        p_nom_extendable=True,
        efficiency=1.0,
    )

    # assume enough local waste heat for CC
    if options["co2_spatial"]:
        bus3 = spatial.co2.locations
        efficiency3 = (
            costs.at["cement capture", "electricity-input"]
            + costs.at["cement capture", "compression-electricity-input"]
        )
    else:
        bus3 = ""
        efficiency3 = 1.0

    n.add(
        "Link",
        spatial.co2.locations,
        suffix=" process emissions CC",
        bus0=spatial.co2.process_emissions,
        bus1="co2 atmosphere",
        bus2=spatial.co2.nodes,
        bus3=bus3,
        carrier="process emissions CC",
        p_nom_extendable=True,
        capital_cost=costs.at["cement capture", "capital_cost"]
        * options["cc_capital_cost_factor"]["cement"],
        efficiency=1 - costs.at["cement capture", "capture_rate"],
        efficiency2=costs.at["cement capture", "capture_rate"],
        efficiency3=-efficiency3,
        lifetime=costs.at["cement capture", "lifetime"],
    )

    if options["ammonia"]:
        if options["ammonia"] == "regional":
            p_set = (
                industrial_demand.loc[spatial.ammonia.locations, "ammonia"].rename(
                    index=lambda x: x + " NH3"
                )
                / nhours
            )
        else:
            p_set = industrial_demand["ammonia"].sum() / nhours

        n.add(
            "Load",
            spatial.ammonia.nodes,
            bus=spatial.ammonia.nodes,
            carrier="NH3",
            p_set=p_set,
        )

    if industrial_demand[["coke", "coal"]].sum().sum() > 0:
        add_carrier_buses(
            n,
            carrier="coal",
            costs=costs,
            spatial=spatial,
            options=options,
            cf_industry=cf_industry,
        )

        mwh_coal_per_mwh_coke = 1.366  # from eurostat energy balance
        p_set = (
            industrial_demand["coal"]
            + mwh_coal_per_mwh_coke * industrial_demand["coke"]
        ) / nhours

        p_set.rename(lambda x: x + " coal for industry", inplace=True)

        if not options["regional_coal_demand"]:
            p_set = p_set.sum()

        n.add(
            "Bus",
            spatial.coal.industry,
            location=spatial.coal.demand_locations,
            carrier="coal for industry",
            unit="MWh_LHV",
        )

        n.add(
            "Load",
            spatial.coal.industry,
            bus=spatial.coal.industry,
            carrier="coal for industry",
            p_set=p_set,
        )

        n.add(
            "Link",
            spatial.coal.industry,
            bus0=spatial.coal.nodes,
            bus1=spatial.coal.industry,
            bus2="co2 atmosphere",
            carrier="coal for industry",
            p_nom_extendable=True,
            efficiency2=costs.at["coal", "CO2 intensity"],
        )


def add_aviation(
    n: pypsa.Network,
    costs: pd.DataFrame,
    pop_layout: pd.DataFrame,
    pop_weighted_energy_totals: pd.DataFrame,
    options: dict,
    spatial: SimpleNamespace,
) -> None:
    logger.info("Add aviation")

    nodes = pop_layout.index
    nhours = n.snapshot_weightings.generators.sum()

    demand_factor = options["aviation_demand_factor"]
    if demand_factor != 1:
        logger.warning(
            f"Changing aviation demand by {demand_factor * 100 - 100:+.2f}%."
        )

    all_aviation = ["total international aviation", "total domestic aviation"]

    p_set = (
        demand_factor
        * pop_weighted_energy_totals.loc[nodes, all_aviation].sum(axis=1)
        * 1e6
        / nhours
    ).rename(lambda x: x + " kerosene for aviation")

    if not options["regional_oil_demand"]:
        p_set = p_set.sum()

    n.add(
        "Bus",
        spatial.oil.kerosene,
        location=spatial.oil.demand_locations,
        carrier="kerosene for aviation",
        unit="MWh_LHV",
    )

    n.add(
        "Load",
        spatial.oil.kerosene,
        bus=spatial.oil.kerosene,
        carrier="kerosene for aviation",
        p_set=p_set,
    )

    n.add(
        "Link",
        spatial.oil.kerosene,
        bus0=spatial.oil.nodes,
        bus1=spatial.oil.kerosene,
        bus2="co2 atmosphere",
        carrier="kerosene for aviation",
        p_nom_extendable=True,
        efficiency2=costs.at["oil", "CO2 intensity"],
    )

    if options["methanol"]["methanol_to_kerosene"]:
        tech = "methanol-to-kerosene"

        logger.info(f"Adding {tech}.")

        capital_cost = costs.at[tech, "capital_cost"] / costs.at[tech, "methanol-input"]

        n.add(
            "Link",
            spatial.h2.locations,
            suffix=f" {tech}",
            carrier=tech,
            capital_cost=capital_cost,
            marginal_cost=costs.at[tech, "VOM"] / costs.at[tech, "methanol-input"],
            bus0=spatial.methanol.nodes,
            bus1=spatial.oil.kerosene,
            bus2=spatial.h2.nodes,
            bus3="co2 atmosphere",
            efficiency=1 / costs.at[tech, "methanol-input"],
            efficiency2=-costs.at[tech, "hydrogen-input"]
            / costs.at[tech, "methanol-input"],
            efficiency3=costs.at["oil", "CO2 intensity"]
            / costs.at[tech, "methanol-input"],
            p_nom_extendable=True,
            lifetime=costs.at[tech, "lifetime"],
        )


def add_shipping(
    n: pypsa.Network,
    costs: pd.DataFrame,
    shipping_demand_file: str,
    pop_layout: pd.DataFrame,
    pop_weighted_energy_totals: pd.DataFrame,
    options: dict,
    spatial: SimpleNamespace,
    investment_year: int,
) -> None:
    logger.info("Add shipping")

    nodes = pop_layout.index
    nhours = n.snapshot_weightings.generators.sum()
    nyears = nhours / 8760

    shipping_hydrogen_share = get(options["shipping_hydrogen_share"], investment_year)
    shipping_methanol_share = get(options["shipping_methanol_share"], investment_year)
    shipping_oil_share = get(options["shipping_oil_share"], investment_year)

    total_share = shipping_hydrogen_share + shipping_methanol_share + shipping_oil_share
    if total_share != 1:
        logger.warning(
            f"Total shipping shares sum up to {total_share:.2%}, corresponding to increased or decreased demand assumptions."
        )

    domestic_navigation = pop_weighted_energy_totals.loc[
        nodes, ["total domestic navigation"]
    ].squeeze()
    # TODO: PyPSA-Eur merge issue - reindex needed because pop_layout covers TYNDP
    # nodes without an own Voronoi region (e.g. ITVI, LUF1), so they are missing
    # from the region-based shipping demand
    international_navigation = (
        pd.read_csv(shipping_demand_file, index_col=0)
        .squeeze(axis=1)
        .reindex(nodes, fill_value=0)
        * nyears
    )
    all_navigation = domestic_navigation + international_navigation
    p_set = all_navigation * 1e6 / nhours

    if shipping_hydrogen_share:
        oil_efficiency = options.get(
            "shipping_oil_efficiency", options.get("shipping_average_efficiency", 0.4)
        )
        efficiency = oil_efficiency / costs.at["fuel cell", "efficiency"]
        shipping_hydrogen_share = get(
            options["shipping_hydrogen_share"], investment_year
        )

        if options["shipping_hydrogen_liquefaction"]:
            n.add(
                "Bus",
                nodes,
                suffix=" H2 liquid",
                carrier="H2 liquid",
                location=nodes,
                unit="MWh_LHV",
            )

            n.add(
                "Link",
                nodes + " H2 liquefaction",
                bus0=nodes + " H2",
                bus1=nodes + " H2 liquid",
                carrier="H2 liquefaction",
                efficiency=costs.at["H2 liquefaction", "efficiency"],
                capital_cost=costs.at["H2 liquefaction", "capital_cost"],
                p_nom_extendable=True,
                lifetime=costs.at["H2 liquefaction", "lifetime"],
            )

            shipping_bus = nodes + " H2 liquid"
        else:
            shipping_bus = nodes + " H2"

        efficiency = (
            options["shipping_oil_efficiency"] / costs.at["fuel cell", "efficiency"]
        )
        p_set_hydrogen = shipping_hydrogen_share * p_set * efficiency

        n.add(
            "Load",
            nodes,
            suffix=" H2 for shipping",
            bus=shipping_bus,
            carrier="H2 for shipping",
            p_set=p_set_hydrogen,
        )

    if shipping_methanol_share:
        efficiency = (
            options["shipping_oil_efficiency"] / options["shipping_methanol_efficiency"]
        )

        p_set_methanol_shipping = (
            shipping_methanol_share
            * p_set.rename(lambda x: x + " shipping methanol")
            * efficiency
        )

        if not options["methanol"]["regional_methanol_demand"]:
            p_set_methanol_shipping = p_set_methanol_shipping.sum()

        n.add(
            "Bus",
            spatial.methanol.shipping,
            location=spatial.methanol.demand_locations,
            carrier="shipping methanol",
            unit="MWh_LHV",
        )

        n.add(
            "Load",
            spatial.methanol.shipping,
            bus=spatial.methanol.shipping,
            carrier="shipping methanol",
            p_set=p_set_methanol_shipping,
        )

        n.add(
            "Link",
            spatial.methanol.shipping,
            bus0=spatial.methanol.nodes,
            bus1=spatial.methanol.shipping,
            bus2="co2 atmosphere",
            carrier="shipping methanol",
            p_nom_extendable=True,
            efficiency2=costs.at["methanolisation", "carbondioxide-input"],
        )

    if shipping_oil_share:
        p_set_oil = shipping_oil_share * p_set.rename(lambda x: x + " shipping oil")

        if not options["regional_oil_demand"]:
            p_set_oil = p_set_oil.sum()

        n.add(
            "Bus",
            spatial.oil.shipping,
            location=spatial.oil.demand_locations,
            carrier="shipping oil",
            unit="MWh_LHV",
        )

        n.add(
            "Load",
            spatial.oil.shipping,
            bus=spatial.oil.shipping,
            carrier="shipping oil",
            p_set=p_set_oil,
        )

        n.add(
            "Link",
            spatial.oil.shipping,
            bus0=spatial.oil.nodes,
            bus1=spatial.oil.shipping,
            bus2="co2 atmosphere",
            carrier="shipping oil",
            p_nom_extendable=True,
            efficiency2=costs.at["oil", "CO2 intensity"],
        )


def add_waste_heat(
    n: pypsa.Network,
    costs: pd.DataFrame,
    options: dict,
    cf_industry: dict,
) -> None:
    """
    Add industrial waste heat utilization capabilities to district heating systems.

    Modifies the network by adding waste heat outputs from various industrial processes
    to urban central heating systems. The amount of waste heat that can be utilized
    is controlled by efficiency parameters and option flags.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object
    costs : pd.DataFrame
        DataFrame containing technology cost and efficiency parameters,
        particularly for methanolisation process
    options : dict
        Configuration dictionary containing boolean flags for different waste heat sources:
        - use_fischer_tropsch_waste_heat
        - use_methanation_waste_heat
        - use_haber_bosch_waste_heat
        - use_methanolisation_waste_heat
        - use_electrolysis_waste_heat
        - use_fuel_cell_waste_heat
    cf_industry : dict
        Dictionary containing conversion factors for industrial processes, including:
        - MWh_H2_per_tNH3_electrolysis
        - MWh_elec_per_tNH3_electrolysis
        - MWh_NH3_per_tNH3

    Returns
    -------
    None
        Modifies the network object in-place by adding waste heat connections

    Notes
    -----
    - Waste heat is only added to buses with carrier "urban central heat"
    - Default efficiency values (like 0.95 for Fischer-Tropsch) might need
      to be moved to configuration
    - The modification adds additional output buses (bus2, bus3, or bus4) to
      existing links representing industrial processes
    """
    logger.info("Add possibility to use industrial waste heat in district heating")

    # AC buses with district heating
    urban_central = n.buses.index[n.buses.carrier == "urban central heat"]
    if not urban_central.empty:
        urban_central = urban_central.str[: -len(" urban central heat")]

        link_carriers = n.links.carrier.unique()

        # Fischer-Tropsch waste heat
        if (
            options["use_fischer_tropsch_waste_heat"]
            and "Fischer-Tropsch" in link_carriers
        ):
            n.links.loc[urban_central + " Fischer-Tropsch", "bus3"] = (
                urban_central + " urban central heat"
            )
            n.links.loc[urban_central + " Fischer-Tropsch", "efficiency3"] = (
                0.95 - n.links.loc[urban_central + " Fischer-Tropsch", "efficiency"]
            ) * options["use_fischer_tropsch_waste_heat"]

        # Sabatier process waste heat
        if options["use_methanation_waste_heat"] and "Sabatier" in link_carriers:
            n.links.loc[urban_central + " Sabatier", "bus3"] = (
                urban_central + " urban central heat"
            )
            n.links.loc[urban_central + " Sabatier", "efficiency3"] = (
                0.95 - n.links.loc[urban_central + " Sabatier", "efficiency"]
            ) * options["use_methanation_waste_heat"]

        # Haber-Bosch process waste heat
        if options["use_haber_bosch_waste_heat"] and "Haber-Bosch" in link_carriers:
            n.links.loc[urban_central + " Haber-Bosch", "bus3"] = (
                urban_central + " urban central heat"
            )
            total_energy_input = (
                cf_industry["MWh_H2_per_tNH3_electrolysis"]
                + cf_industry["MWh_elec_per_tNH3_electrolysis"]
            ) / cf_industry["MWh_NH3_per_tNH3"]
            electricity_input = (
                cf_industry["MWh_elec_per_tNH3_electrolysis"]
                / cf_industry["MWh_NH3_per_tNH3"]
            )
            n.links.loc[urban_central + " Haber-Bosch", "efficiency3"] = (
                0.15 * total_energy_input / electricity_input
            ) * options["use_haber_bosch_waste_heat"]

        # Methanolisation waste heat
        if (
            options["use_methanolisation_waste_heat"]
            and "methanolisation" in link_carriers
        ):
            n.links.loc[urban_central + " methanolisation", "bus4"] = (
                urban_central + " urban central heat"
            )
            n.links.loc[urban_central + " methanolisation", "efficiency4"] = (
                costs.at["methanolisation", "heat-output"]
                / costs.at["methanolisation", "hydrogen-input"]
            ) * options["use_methanolisation_waste_heat"]

        # Electrolysis waste heat
        if (
            options["use_electrolysis_waste_heat"]
            and "H2 Electrolysis" in link_carriers
        ):
            n.links.loc[urban_central + " H2 Electrolysis", "bus2"] = (
                urban_central + " urban central heat"
            )
            n.links.loc[urban_central + " H2 Electrolysis", "efficiency2"] = (
                0.84 - n.links.loc[urban_central + " H2 Electrolysis", "efficiency"]
            ) * options["use_electrolysis_waste_heat"]

        # Fuel cell waste heat
        if options["use_fuel_cell_waste_heat"] and "H2 Fuel Cell" in link_carriers:
            n.links.loc[urban_central + " H2 Fuel Cell", "bus2"] = (
                urban_central + " urban central heat"
            )
            n.links.loc[urban_central + " H2 Fuel Cell", "efficiency2"] = (
                0.95 - n.links.loc[urban_central + " H2 Fuel Cell", "efficiency"]
            ) * options["use_fuel_cell_waste_heat"]


def add_agriculture(
    n: pypsa.Network,
    costs: pd.DataFrame,
    pop_layout: pd.DataFrame,
    pop_weighted_energy_totals: pd.DataFrame,
    investment_year: int,
    options: dict,
    spatial: SimpleNamespace,
) -> None:
    """
    Add agriculture, forestry and fishing sector loads to the network.

    Creates electrical loads, heat loads, and machinery-related components (both electric
    and oil-based) for the agricultural sector, distributed according to population weights.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object
    costs : pd.DataFrame
        DataFrame containing cost parameters, must include 'oil' index with 'CO2 intensity'
    pop_layout : pd.DataFrame
        Population distribution by node
    pop_weighted_energy_totals : pd.DataFrame
        Energy totals weighted by population, must include columns:
        ['total agriculture electricity', 'total agriculture heat',
         'total agriculture machinery']
    investment_year : int
        Year for which to get time-dependent parameters
    options : dict
        Configuration dictionary containing:
        - agriculture_machinery_electric_share: float or dict
        - agriculture_machinery_oil_share: float or dict
        - agriculture_machinery_fuel_efficiency: float
        - agriculture_machinery_electric_efficiency: float
        - regional_oil_demand: bool
    spatial : SimpleNamespace
        Namespace containing spatial definitions, must include:
        - oil.agriculture_machinery
        - oil.demand_locations
        - oil.nodes

    Returns
    -------
    None
        Modifies the network object in-place by adding loads and components

    Notes
    -----
    The function adds three types of loads:
    1. Agricultural electricity consumption
    2. Agricultural heat demand
    3. Agricultural machinery energy demand (split between electricity and oil)
    """
    logger.info("Add agriculture, forestry and fishing sector.")

    nodes = pop_layout.index
    nhours = n.snapshot_weightings.generators.sum()

    # electricity
    n.add(
        "Load",
        nodes,
        suffix=" agriculture electricity",
        bus=nodes,
        carrier="agriculture electricity",
        p_set=pop_weighted_energy_totals.loc[nodes, "total agriculture electricity"]
        * 1e6
        / nhours,
    )

    # heat
    n.add(
        "Load",
        nodes,
        suffix=" agriculture heat",
        bus=nodes + " services rural heat",
        carrier="agriculture heat",
        p_set=pop_weighted_energy_totals.loc[nodes, "total agriculture heat"]
        * 1e6
        / nhours,
    )

    # machinery

    electric_share = get(
        options["agriculture_machinery_electric_share"], investment_year
    )
    oil_share = get(options["agriculture_machinery_oil_share"], investment_year)

    total_share = electric_share + oil_share
    if total_share != 1:
        logger.warning(
            f"Total agriculture machinery shares sum up to {total_share:.2%}, corresponding to increased or decreased demand assumptions."
        )

    machinery_nodal_energy = (
        pop_weighted_energy_totals.loc[nodes, "total agriculture machinery"] * 1e6
    )

    if electric_share > 0:
        efficiency_gain = (
            options["agriculture_machinery_fuel_efficiency"]
            / options["agriculture_machinery_electric_efficiency"]
        )

        n.add(
            "Load",
            nodes,
            suffix=" agriculture machinery electric",
            bus=nodes,
            carrier="agriculture machinery electric",
            p_set=electric_share / efficiency_gain * machinery_nodal_energy / nhours,
        )

    if oil_share > 0:
        p_set = (
            oil_share
            * machinery_nodal_energy.rename(lambda x: x + " agriculture machinery oil")
            / nhours
        )

        if not options["regional_oil_demand"]:
            p_set = p_set.sum()

        n.add(
            "Bus",
            spatial.oil.agriculture_machinery,
            location=spatial.oil.demand_locations,
            carrier="agriculture machinery oil",
            unit="MWh_LHV",
        )

        n.add(
            "Load",
            spatial.oil.agriculture_machinery,
            bus=spatial.oil.agriculture_machinery,
            carrier="agriculture machinery oil",
            p_set=p_set,
        )

        n.add(
            "Link",
            spatial.oil.agriculture_machinery,
            bus0=spatial.oil.nodes,
            bus1=spatial.oil.agriculture_machinery,
            bus2="co2 atmosphere",
            carrier="agriculture machinery oil",
            p_nom_extendable=True,
            efficiency2=costs.at["oil", "CO2 intensity"],
        )


def decentral(n):
    """
    Removes the electricity transmission system.
    """
    n.lines.drop(n.lines.index, inplace=True)
    n.links.drop(n.links.index[n.links.carrier.isin(["DC", "B2B"])], inplace=True)


def remove_h2_network(n):
    n.links.drop(
        n.links.index[n.links.carrier.str.contains("H2 pipeline")], inplace=True
    )

    if "EU H2 Store" in n.stores.index:
        n.stores.drop("EU H2 Store", inplace=True)


def _sum_keep_na(s):
    """
    Sum keeping all-NaN groups as NaN instead of collapsing them to 0.

    """
    return s.sum(min_count=1)


aggregate_dict = {
    "p_nom": pd.Series.sum,
    "s_nom": pd.Series.sum,
    "v_nom": "max",
    "v_mag_pu_max": "min",
    "v_mag_pu_min": "max",
    "p_nom_max": pd.Series.sum,
    "s_nom_max": pd.Series.sum,
    "p_nom_min": pd.Series.sum,
    "s_nom_min": pd.Series.sum,
    "v_ang_min": "max",
    "v_ang_max": "min",
    "terrain_factor": "mean",
    "num_parallel": "sum",
    "p_set": _sum_keep_na,
    "e_initial": "sum",
    "e_nom": pd.Series.sum,
    "e_nom_max": pd.Series.sum,
    "e_nom_min": pd.Series.sum,
    "state_of_charge_initial": "sum",
    "state_of_charge_set": _sum_keep_na,
    "inflow": "sum",
    "p_max_pu": "first",
    "x": "mean",
    "y": "mean",
}


def cluster_heat_buses(n):
    """
    Cluster residential and service heat buses to one representative bus.

    This can be done to save memory and speed up optimisation
    """

    def define_clustering(attributes, aggregate_dict):
        """
        Define how attributes should be clustered.
        Input:
            attributes    : pd.Index()
            aggregate_dict: dictionary (key: name of attribute, value
                                        clustering method)

        Returns:
            agg           : clustering dictionary
        """
        keys = attributes.intersection(aggregate_dict.keys())
        agg = dict(
            zip(
                attributes.difference(keys),
                ["first"] * len(df.columns.difference(keys)),
            )
        )
        for key in keys:
            agg[key] = aggregate_dict[key]
        return agg

    logger.info("Cluster residential and service heat buses.")
    components = ["Bus", "Carrier", "Generator", "Link", "Load", "Store"]

    for c in n.components[components]:
        if c.static.empty:
            continue
        df = c.static
        cols = df.columns[
            df.columns.str.contains("bus")
            | (df.columns == "carrier")
            | (df.columns == "nice_name")
        ]

        # rename columns and index
        df[cols] = df[cols].apply(
            lambda x: x.str.replace("residential ", "").str.replace("services ", ""),
            axis=1,
        )
        df = df.rename(
            index=lambda x: x.replace("residential ", "").replace("services ", "")
        )

        # cluster heat nodes
        # static dataframe
        agg = define_clustering(df.columns, aggregate_dict)
        df = df.groupby(level=0).agg(agg)
        # time-varying data
        pnl = c.dynamic
        agg = define_clustering(pd.Index(pnl.keys()), aggregate_dict)
        for k in pnl.keys():

            def renamer(s):
                return s.replace("residential ", "").replace("services ", "")

            pnl[k] = pnl[k].T.groupby(renamer).agg(agg[k]).T

        # remove unclustered assets of service/residential
        to_drop = c.static.index.difference(df.index)
        n.remove(c.name, to_drop)
        # add clustered assets
        to_add = df.index.difference(c.static.index)
        n.add(c.name, df.loc[to_add].index, **df.loc[to_add])


def scale_ramp_limits(n: pypsa.Network) -> None:
    """
    Scale hourly ramp limits to match snapshot durations for generators and links.

    Parameters
    ----------
    n : pypsa.Network
        PyPSA network with ramp limits given per unit of nominal power per hour.

    Returns
    -------
    None
        Modifies the network in-place. Ramp limits that are constant across
        snapshots are set as static values. Otherwise, they are set as
        time-varying values and the static ones are reset to their default.
    """
    hours = n.snapshot_weightings.generators
    for c in n.components[{"Generator", "Link"}]:
        for attr in ["ramp_limit_up", "ramp_limit_down"]:
            limits = n.get_switchable_as_dense(c.name, attr).dropna(axis=1, how="all")
            if limits.empty:
                continue
            logger.info(
                f"Scale {attr} of {limits.shape[1]} {c.list_name} to match snapshot durations."
            )
            scaled = limits.mul(hours, axis=0).clip(upper=1.0)
            is_constant = scaled.eq(scaled.iloc[0]).all()
            c.static.loc[limits.columns, attr] = scaled.iloc[0].where(
                is_constant, c.defaults.at[attr, "default"]
            )
            c.dynamic[attr] = scaled.loc[:, ~is_constant]


def set_temporal_aggregation(n, temporal, snapshot_weightings):
    """
    Aggregate time-varying data according to `clustering.temporal` config.
    """
    resolution = get_temporal_resolution(temporal)
    if resolution is None:
        logger.info("No temporal aggregation. Using native resolution.")
        return n
    method, value = resolution
    if method == "representative":
        logger.info("Use every %s snapshot as representative", value)
        n.set_snapshots(n.snapshots[::value])
        n.snapshot_weightings *= value
        scale_ramp_limits(n)
        return n
    else:
        # Averaging and segmentation use the precomputed snapshot weightings
        snapshot_weightings = pd.read_csv(
            snapshot_weightings, index_col=0, parse_dates=True
        )

        # Define a series used for aggregation, mapping each hour in
        # n.snapshots to the closest previous timestep in
        # snapshot_weightings.index
        aggregation_map = (
            pd.Series(
                snapshot_weightings.index.get_indexer(n.snapshots), index=n.snapshots
            )
            .replace(-1, np.nan)
            .ffill()
            .astype(int)
            .map(lambda i: snapshot_weightings.index[i])
        )

        m = n.copy(snapshots=[])
        m.set_snapshots(snapshot_weightings.index)
        m.snapshot_weightings = snapshot_weightings

        # Aggregation all time-varying data.
        for c in n.components:
            pnl = getattr(m, c.list_name + "_t")
            for k, df in c.dynamic.items():
                if not df.empty:
                    if c.list_name == "stores" and k == "e_max_pu":
                        pnl[k] = df.groupby(aggregation_map).min()
                    elif c.list_name == "stores" and k == "e_min_pu":
                        pnl[k] = df.groupby(aggregation_map).max()
                    else:
                        pnl[k] = df.groupby(aggregation_map).mean()

        scale_ramp_limits(m)

        return m


def lossy_bidirectional_links(n, carrier, efficiencies={}):
    """Split bidirectional links into two unidirectional links to include transmission losses."""

    carrier_i = n.links.query("carrier == @carrier").index

    if all((v == 1.0) for v in efficiencies.values()) or carrier_i.empty:
        return

    efficiency_static = efficiencies.get("efficiency_static", 1)
    efficiency_per_1000km = efficiencies.get("efficiency_per_1000km", 1)
    compression_per_1000km = efficiencies.get("compression_per_1000km", 0)

    logger.info(
        f"Specified losses for {carrier} transmission "
        f"(static: {efficiency_static}, per 1000km: {efficiency_per_1000km}, compression per 1000km: {compression_per_1000km}). "
        "Splitting bidirectional links."
    )

    n.links.loc[carrier_i, "p_min_pu"] = 0
    n.links.loc[carrier_i, "efficiency"] = (
        efficiency_static
        * efficiency_per_1000km ** (n.links.loc[carrier_i, "length"] / 1e3)
    )
    rev_links = (
        n.links.loc[carrier_i].copy().rename({"bus0": "bus1", "bus1": "bus0"}, axis=1)
    )
    rev_links["length_original"] = rev_links["length"]
    rev_links["capital_cost"] = 0
    rev_links["length"] = 0
    rev_links["reversed"] = True
    rev_links.index = rev_links.index.map(lambda x: x + "-reversed")

    n.links["reversed"] = n.links.get("reversed", False)
    n.links = pd.concat([n.links, rev_links], sort=False)
    n.links["length_original"] = n.links["length_original"].fillna(n.links.length)

    # do compression losses after concatenation to take electricity consumption at bus0 in either direction
    carrier_i = n.links.query("carrier == @carrier").index
    if compression_per_1000km > 0:
        n.links.loc[carrier_i, "bus2"] = n.links.loc[carrier_i, "bus0"].map(
            n.buses.location
        )  # electricity
        n.links.loc[carrier_i, "efficiency2"] = (
            -compression_per_1000km * n.links.loc[carrier_i, "length_original"] / 1e3
        )


def add_enhanced_geothermal(
    n,
    costs,
    costs_config,
    egs_potentials,
    egs_overlap,
    egs_config,
    spatial,
    egs_capacity_factors=None,
):
    """
    Add Enhanced Geothermal System (EGS) potential to the network model.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    egs_potentials : str
        Path to CSV file containing EGS potential data.
    egs_overlap : str
        Path to CSV file defining overlap between gridded geothermal potential
        estimation and bus regions.
    costs : pd.DataFrame
        Technology cost assumptions including fields for lifetime, FOM, investment,
        and efficiency parameters.
    egs_config : dict
        Configuration for enhanced geothermal systems with keys:
        - var_cf : bool
            Whether to use time-varying capacity factors
        - flexible : bool
            Whether to add flexible operation using geothermal reservoir
        - max_hours : float
            Maximum hours of storage if flexible
        - max_boost : float
            Maximum power boost factor if flexible
    costs_config : dict
        General cost configuration containing:
        - fill_values : dict
            With key 'discount rate' for financial calculations
    spatial : SimpleNamespace
        Configuration options containing at least:
            - geothermal_heat.df: DataFrame with geothermal_heat network nodes
    egs_capacity_factors : str, optional
        Path to CSV file with time-varying capacity factors.
        Required if egs_config['var_cf'] is True.

    Returns
    -------
    None
        Modifies the network object in-place by adding EGS components.

    Notes
    -----
    Implements EGS with 2020 CAPEX from Aghahosseini et al 2021.
    The function adds various components to the network:
    - Geothermal heat generators and buses
    - Organic Rankine Cycle links for electricity generation
    - District heating links if urban central heat exists
    - Optional storage units for flexible operation
    """
    if len(spatial.geothermal_heat.nodes) > 1:
        logger.warning(
            "'add_enhanced_geothermal' not implemented for multiple geothermal nodes."
        )
    logger.info(
        "[EGS] implemented with 2020 CAPEX from Aghahosseini et al 2021: 'From hot rock to...'."
    )
    logger.info(
        "[EGS] Recommended usage scales CAPEX to future cost expectations using config 'adjustments'."
    )
    logger.info("[EGS] During this the relevant carriers are:")
    logger.info("[EGS] drilling part -> 'geothermal heat'")
    logger.info(
        "[EGS] electricity generation part -> 'geothermal organic rankine cycle'"
    )
    logger.info("[EGS] district heat distribution part -> 'geothermal district heat'")

    # matrix defining the overlap between gridded geothermal potential estimation, and bus regions
    overlap = pd.read_csv(egs_overlap, index_col=0)
    overlap.columns = overlap.columns.astype(int)
    egs_potentials = pd.read_csv(egs_potentials, index_col=0)

    Nyears = n.snapshot_weightings.generators.sum() / 8760
    dr = costs_config["fill_values"]["discount rate"]
    lt = costs.at["geothermal", "lifetime"]
    FOM = costs.at["geothermal", "FOM"]

    egs_annuity = calculate_annuity(lt, dr)

    # under egs optimism, the expected cost reductions also cover costs for ORC
    # hence, the ORC costs are no longer taken from technology-data
    orc_capex = costs.at["organic rankine cycle", "investment"]

    # cost for ORC is subtracted, as it is already included in the geothermal cost.
    # The orc cost are attributed to a separate link representing the ORC.
    # also capital_cost conversion Euro/kW -> Euro/MW

    egs_potentials["capital_cost"] = (
        (egs_annuity + FOM / (1.0 + FOM))
        * (egs_potentials["CAPEX"] * 1e3 - orc_capex)
        * Nyears
    )

    assert (egs_potentials["capital_cost"] > 0).all(), (
        "Error in EGS cost, negative values found."
    )

    orc_annuity = calculate_annuity(costs.at["organic rankine cycle", "lifetime"], dr)
    orc_capital_cost = (orc_annuity + FOM / (1 + FOM)) * orc_capex * Nyears

    efficiency_orc = costs.at["organic rankine cycle", "efficiency"]
    efficiency_dh = costs.at["geothermal", "district heat-input"]

    # p_nom_max conversion GW -> MW
    egs_potentials["p_nom_max"] = egs_potentials["p_nom_max"] * 1000.0

    # not using add_carrier_buses, as we are not interested in a Store
    n.add("Carrier", "geothermal heat")

    n.add(
        "Bus",
        spatial.geothermal_heat.nodes,
        carrier="geothermal heat",
        unit="MWh_th",
    )

    n.add(
        "Generator",
        spatial.geothermal_heat.nodes,
        bus=spatial.geothermal_heat.nodes,
        carrier="geothermal heat",
        p_nom_extendable=True,
    )

    if egs_config["var_cf"]:
        efficiency = pd.read_csv(egs_capacity_factors, parse_dates=True, index_col=0)
        logger.info("Adding Enhanced Geothermal with time-varying capacity factors.")
    else:
        efficiency = 1.0

    # if urban central heat exists, adds geothermal as CHP
    as_chp = "urban central heat" in n.loads.carrier.unique()

    if as_chp:
        logger.info("Adding EGS as Combined Heat and Power.")

    else:
        logger.info("Adding EGS for Electricity Only.")

    for bus, bus_overlap in overlap.iterrows():
        if not bus_overlap.sum():
            continue

        overlap = bus_overlap.loc[bus_overlap > 0.0]
        bus_egs = egs_potentials.loc[overlap.index]

        if not len(bus_egs):
            continue

        bus_egs["p_nom_max"] = bus_egs["p_nom_max"].multiply(bus_overlap)
        bus_egs = bus_egs.loc[bus_egs.p_nom_max > 0.0]

        appendix = " " + pd.Index(np.arange(len(bus_egs)).astype(str))

        # add surface bus
        n.add(
            "Bus",
            pd.Index([f"{bus} geothermal heat surface"]),
            location=bus,
            unit="MWh_th",
            carrier="geothermal heat",
        )

        bus_egs.index = np.arange(len(bus_egs)).astype(str)
        well_name = f"{bus} enhanced geothermal" + appendix

        if egs_config["var_cf"]:
            bus_eta = pd.concat(
                (efficiency[bus].rename(idx) for idx in well_name),
                axis=1,
            ).loc[n.snapshots]
        else:
            bus_eta = efficiency

        p_nom_max = bus_egs["p_nom_max"]
        capital_cost = bus_egs["capital_cost"]
        bus1 = pd.Series(f"{bus} geothermal heat surface", well_name)

        # adding geothermal wells as multiple generators to represent supply curve
        n.add(
            "Link",
            well_name,
            bus0=spatial.geothermal_heat.nodes,
            bus1=bus1,
            carrier="geothermal heat",
            p_nom_extendable=True,
            p_nom_max=p_nom_max.set_axis(well_name) / efficiency_orc,
            capital_cost=capital_cost.set_axis(well_name) * efficiency_orc,
            efficiency=bus_eta,
            lifetime=costs.at["geothermal", "lifetime"],
        )

        # adding Organic Rankine Cycle as a single link
        n.add(
            "Link",
            bus + " geothermal organic rankine cycle",
            bus0=f"{bus} geothermal heat surface",
            bus1=bus,
            p_nom_extendable=True,
            carrier="geothermal organic rankine cycle",
            capital_cost=orc_capital_cost * efficiency_orc,
            efficiency=efficiency_orc,
            lifetime=costs.at["organic rankine cycle", "lifetime"],
        )

        if as_chp and bus + " urban central heat" in n.buses.index:
            n.add(
                "Link",
                bus + " geothermal heat district heat",
                bus0=f"{bus} geothermal heat surface",
                bus1=bus + " urban central heat",
                carrier="geothermal district heat",
                capital_cost=orc_capital_cost
                * efficiency_orc
                * costs.at["geothermal", "district heat surcharge"]
                / 100.0,
                efficiency=efficiency_dh,
                p_nom_extendable=True,
                lifetime=costs.at["geothermal", "lifetime"],
            )

        if egs_config["flexible"]:
            # this StorageUnit represents flexible operation using the geothermal reservoir.
            # Hence, it is counter-intuitive to install it at the surface bus,
            # this is however the more lean and computationally efficient solution.

            max_hours = egs_config["max_hours"]
            boost = egs_config["max_boost"]

            n.add(
                "StorageUnit",
                bus + " geothermal reservoir",
                bus=f"{bus} geothermal heat surface",
                carrier="geothermal heat",
                p_nom_extendable=True,
                p_min_pu=-boost,
                max_hours=max_hours,
                cyclic_state_of_charge=True,
            )


def add_import_options(
    n: pypsa.Network,
    costs: pd.DataFrame,
    options: dict,
    spatial: SimpleNamespace,
    gas_input_nodes: pd.DataFrame,
    h2_imports_tyndp_fn: str,
    h2_import_profiles_tyndp_fn: str,
    synfuel_generators: pd.DataFrame | None,
):
    """
    Add green energy import options.

    Parameters
    ----------
    n : pypsa.Network
    costs : pd.DataFrame
    options : dict
        Options from snakemake.params["sector"].
    spatial : SimpleNamespace
        Configuration options containing spatial information on methanol, oil, gas, ammonia and h2_tyndp nodes
    gas_input_nodes : pd.DataFrame
        Locations of gas input nodes split by LNG and pipeline.
    h2_imports_tyndp_fn : str
        Path to file containing H2 import corridor properties (bus0, Type,
        p_nom, marginal_cost) from TYNDP 2026 input data.
    h2_import_profiles_tyndp_fn : str
        Path to file containing hourly ``p_max_pu`` for the subset of H2
        import corridors with a TYNDP 2026 time-series capacity profile.
    synfuel_generators : pd.DataFrame | None
        DataFrame with synthetic fuel generator properties, including the import
        offer price.
    """

    import_config = options["imports"]
    import_options = import_config["price"]
    carriers = import_config["carriers"] or import_options
    logger.info(f"Adding import options:\n{pd.Series(carriers)}")

    if "methanol" in carriers:
        co2_intensity = costs.at["methanolisation", "carbondioxide-input"]

        n.add(
            "Link",
            spatial.methanol.nodes,
            suffix=" import",
            carrier="import methanol",
            bus0="co2 atmosphere",
            bus1=spatial.methanol.nodes,
            efficiency=1 / co2_intensity,
            marginal_cost=import_options["methanol"] / co2_intensity,
            p_nom=1e7,
        )

    if "oil" in carriers:
        co2_intensity = costs.at["oil", "CO2 intensity"]

        n.add(
            "Link",
            spatial.oil.nodes,
            suffix=" import",
            carrier="import oil",
            bus0="co2 atmosphere",
            bus1=spatial.oil.nodes,
            efficiency=1 / co2_intensity,
            marginal_cost=import_options["oil"] / co2_intensity,
            p_nom=1e7,
        )

    if "gas" in carriers:
        co2_intensity = costs.at["gas", "CO2 intensity"]

        p_nom = gas_input_nodes["lng"].dropna()
        p_nom.rename(lambda x: x + " gas", inplace=True)  #
        if len(spatial.gas.nodes) == 1:
            p_nom = p_nom.sum()
            nodes = spatial.gas.nodes
        else:
            nodes = p_nom.index

        n.add(
            "Link",
            nodes,
            suffix=" import",
            carrier="import gas",
            bus0="co2 atmosphere",
            bus1=nodes,
            efficiency=1 / co2_intensity,
            marginal_cost=import_options["gas"] / co2_intensity,
            p_nom=p_nom / co2_intensity,
        )

    if "NH3" in carriers:
        if options["ammonia"]:
            n.add(
                "Generator",
                spatial.ammonia.nodes,
                suffix=" import",
                bus=spatial.ammonia.nodes,
                carrier="import NH3",
                p_nom=1e7,
                marginal_cost=import_options["NH3"],
            )

        else:
            logger.warning(
                "Skipping specified ammonia imports because ammonia carrier is not present."
            )

    if "H2" in carriers:
        if options["h2_topology_tyndp"]:
            logger.info("Adding TYNDP H2 import.")

            import_potentials_h2 = pd.read_csv(h2_imports_tyndp_fn, index_col=0)
            import_profiles_h2 = pd.read_csv(
                h2_import_profiles_tyndp_fn, index_col=0, parse_dates=True
            )

            n.add(
                "Generator",
                import_potentials_h2.index,
                suffix=" H2 import",
                bus=import_potentials_h2.bus0.values,
                carrier="H2 import " + import_potentials_h2.Type.values,
                p_nom_extendable=False,
                p_nom=import_potentials_h2.p_nom.values,
                marginal_cost=import_potentials_h2.marginal_cost.values,
            )

            import_capacity = import_potentials_h2.groupby("bus0").p_nom.sum().round()
            pipeline_capacity = (
                n.links.query("carrier == 'H2 pipeline'")
                .groupby("bus0")
                .p_nom.sum()
                .reindex(import_capacity.index, fill_value=0.0)
                .round()
            )
            insufficient = import_capacity.index[import_capacity > pipeline_capacity]
            if not insufficient.empty:
                logger.warning(
                    "H2 import capacity exceeds outgoing H2 pipeline capacity at "
                    f"import buses: {insufficient.tolist()}"
                )

            if not import_profiles_h2.empty:
                p_max_pu = import_profiles_h2.reindex(n.snapshots)
                missing = p_max_pu.columns[p_max_pu.isna().any()]
                if not missing.empty:
                    raise ValueError(
                        "TYNDP H2 import profiles do not cover all snapshots. "
                        f"Missing values for: {missing.tolist()}"
                    )
                n.generators_t.p_max_pu[import_profiles_h2.columns + " H2 import"] = (
                    p_max_pu.values
                )

        else:
            p_nom = gas_input_nodes["pipeline"].dropna()
            p_nom.rename(lambda x: x + " H2", inplace=True)
            n.add(
                "Generator",
                p_nom.index,
                suffix=" import",
                bus=p_nom.index,
                carrier="import H2",
                p_nom=p_nom,
                marginal_cost=import_options["H2"],
            )

    synfuels = options["synfuels_tyndp"]["carriers"]
    synfuel_imports = pd.Index(list(synfuels)).intersection(list(carriers))
    if not (skipped := synfuel_imports.difference(n.buses.carrier)).empty:
        logger.warning(
            f"Skipping synthetic fuel imports without a synthetic fuel bus: {skipped.tolist()}"
        )
    for fuel in synfuel_imports.intersection(n.buses.carrier):
        bus = f"EU {fuel}"
        n.add(
            "Bus",
            f"{bus} import",
            location="EU",
            carrier=f"{fuel} import",
            unit="MWh_H2",
        )
        n.add(
            "Generator",
            f"{bus} import",
            bus=f"{bus} import",
            carrier=fuel,
            p_nom=1e7,
        )
        n.add(
            "Link",
            f"{bus} import",
            bus0=f"{bus} import",
            bus1=bus,
            bus2="co2 atmosphere",
            carrier=f"{fuel} import",
            efficiency=1.0,
            efficiency2=-(
                costs.at[f"{fuel} to {synfuels[fuel]}", "efficiency"]
                * costs.at[synfuels[fuel], "CO2 intensity"]
            ),
            marginal_cost=synfuel_generators.at[fuel, "marginal_cost"],
            p_nom=1e7,
        )


def _add_hydro_store(n, carrier, nodes, costs, inflows=False, pump=True):
    """
    Add TYNDP store-based hydro with or without pump and inflows to the network.
    """
    cost_tech = "PHS" if pump else "hydro"

    # Add a Bus for connecting Store and Links
    n.add("Bus", nodes + f" {carrier}", carrier=carrier, location=nodes)

    # Add a dispatch Link for the turbine
    # TODO: update when tyndp hydro technology assumptions are included in costs_processed.csv (incl. marginal cost)
    n.add(
        "Link",
        nodes + f" {carrier}-turbine",
        bus0=nodes + f" {carrier}",
        bus1=nodes,
        carrier=f"{carrier}-turbine",
        capital_cost=costs.at[
            cost_tech, "capital_cost"
        ],  # Capital costs are tracked via the Turbine component
    )

    # Add a store Link for the pump
    # TODO: update when tyndp hydro technology assumptions are included in costs_processed.csv
    if pump:
        n.add(
            "Link",
            nodes + f" {carrier}-pump",
            bus0=nodes,
            bus1=nodes + f" {carrier}",
            carrier=f"{carrier}-pump",
            efficiency=costs.at["PHS", "efficiency"],
        )

    # Add a Store to track depletion of reservoir
    n.add(
        "Store",
        nodes + f" {carrier}",
        carrier=carrier,
        bus=nodes + f" {carrier}",
        e_cyclic=True,  # TODO: Validate cyclicity assumption
    )

    # Add inflow generator
    if inflows:
        n.add("Carrier", f"{carrier}-inflows", co2_emissions=0)
        n.add(
            "Generator",
            nodes + f" {carrier}-inflows",
            bus=nodes + f" {carrier}",
            carrier=f"{carrier}-inflows",
        )


def add_hydro_tyndp(
    n: pypsa.Network,
    costs: pd.DataFrame,
    tyndp_hydro: list,
) -> None:
    """
    Add TYNDP hydro technology components to the network.

    Adds up to five different TYNDP hydro technologies if specified via the configuration:

    - Run of River (hydro-ror):
            Generator. Inflows can be added with p_max_pu.
    - Pondage (hydro-pondage) and Reservoir (hydro-reservoir):
            Store with Reservoir capacity (extra bus), Link with turbine capacity and
            additional generator for inflows, whose curtailment represents spillage.
    - Pump Storage (hydro-phs):
            Store with Reservoir capacity (extra bus), Link with turbine capacity, Link with
            pump capacity and additional generator for inflows. Inflows can be added to the generator with p_max_pu.
    - Pure Pump Storage (no inflows) (hydro-phs-pure):
            Store with Reservoir capacity (extra bus), Link with turbine capacity and
            Link with pump capacity.

    Parameters
    ----------
    n : pypsa.Network
        The PyPSA network container object.
    costs : pd.DataFrame
        DataFrame containing cost and technical parameters for different technologies.
    tyndp_hydro : list
        List of TYNDP hydro technologies to attach to the network.


    Returns
    -------
    None
        Modifies the network object in-place by adding hydro components.
    """
    logger.info(f"Adding TYNDP hydro technologies: {', '.join(tyndp_hydro)}.")

    nodes = n.buses.query("carrier == 'AC'").index

    # Attach hydro-ror as generator, capacities and inflows will be added later
    # TODO: update when tyndp hydro technology assumptions are included in costs_processed.csv
    if "hydro-ror" in tyndp_hydro:
        n.add(
            "Generator",
            nodes + " hydro-ror",
            carrier="hydro-ror",
            bus=nodes,
            capital_cost=costs.at["ror", "capital_cost"],
        )

    # Attach hydro-pondage and hydro-reservoir as Store, turbine Link and additional generator for inflows
    for tech in ["hydro-pondage", "hydro-reservoir"]:
        if tech in tyndp_hydro:
            _add_hydro_store(n, tech, nodes, costs, inflows=True, pump=False)

    # Attach hydro-phs as Store, Links and additional generator for inflows
    if "hydro-phs" in tyndp_hydro:
        _add_hydro_store(n, "hydro-phs", nodes, costs, inflows=True)

    # Attach hydro-phs-pure as Store and Links
    if "hydro-phs-pure" in tyndp_hydro:
        _add_hydro_store(n, "hydro-phs-pure", nodes, costs, inflows=False)


def main(
    n: pypsa.Network,
    inputs,
    params,
    costs: pd.DataFrame,
    nyears: float,
    current_horizon: int,
) -> None:
    logger.info("Adding sector components")
    foresight = params.foresight

    options = params.sector
    cf_industry = params.industry

    investment_year = current_horizon

    tyndp_scenario = params.tyndp_scenario

    if inputs.tyndp_electricity_ntc:
        logger.info(
            f"Overlaying TYNDP electricity NTC for planning horizon {current_horizon}"
        )
        apply_tyndp_electricity_ntc(n, inputs.tyndp_electricity_ntc, current_horizon)

    if params.load["source"] == "tyndp":
        logger.info(
            f"Attaching electrical load from {params.load['source']} to the network"
        )
        attach_load(
            n=n,
            load_fn=inputs.load_tyndp,
            scaling=params.load["scaling_factor"],
            overwrite=True,
        )

    pop_layout = pd.read_csv(inputs.clustered_pop_layout, index_col=0)
    nhours = n.snapshot_weightings.generators.sum()

    pop_weighted_energy_totals = (
        pd.read_csv(inputs["pop_weighted_energy_totals"], index_col=0) * nyears
    )

    if options["heating"]:
        pop_weighted_heat_totals = (
            pd.read_csv(inputs["pop_weighted_heat_totals"], index_col=0) * nyears
        )
        pop_weighted_energy_totals.update(pop_weighted_heat_totals)

    fn = inputs.gas_input_nodes_simplified
    gas_input_nodes = pd.read_csv(fn, index_col=0) if fn else None

    tyndp_carrier_mapping = pd.read_csv(inputs.carrier_mapping).set_index(
        "open_tyndp_index"
    )
    profiles_pecd = (
        tyndp_carrier_mapping.set_index("open_tyndp_carrier")
        .pecd_carrier.dropna()
        .to_dict()
    )
    tyndp_renewable_carriers = params.electricity["tyndp_renewable_carriers"]
    profiles_pecd = {
        f"profile_{k}": inputs.get(f"pecd_profile_{v}")
        for k, v in profiles_pecd.items()
        if k in tyndp_renewable_carriers
    }

    carriers_to_keep = params.pypsa_eur
    patch_electricity_network(n, carriers_to_keep)

    fn = inputs.heating_efficiencies
    year = int(params["energy_totals_year"])
    heating_efficiencies = pd.read_csv(fn, index_col=[1, 0]).loc[year]

    buses_h2_file = inputs.buses_h2 if options["h2_topology_tyndp"] else None
    spatial = define_spatial(
        pop_layout.index,
        options,
        buses_h2_file=buses_h2_file,
    )

    if foresight in ["myopic", "perfect"]:
        fuel_carriers = params.fuel_carriers
        for carrier in fuel_carriers:
            add_carrier_buses(
                n=n,
                carrier=carrier,
                costs=costs,
                spatial=spatial,
                options=options,
                cf_industry=cf_industry,
            )

    add_eu_bus(n)

    emission_prices = params["emission_prices"]
    co2_price = (
        get(emission_prices["co2"], investment_year)
        if emission_prices["enable"]
        else 0.0
    )
    add_co2_tracking(
        n,
        costs,
        options,
        spatial,
        sequestration_potential_file=inputs["sequestration_potential"],
        co2_price=co2_price,
        co2_liquefaction=options["co2_network_liquefaction"],
    )

    # Get mapping of conventional technologies and fuels and list of conventional thermal technologies
    tyndp_conventional_dict, tyndp_conventional_thermals = (
        get_tyndp_conventional_thermals(
            mapping=tyndp_carrier_mapping,
            tyndp_conventional_carriers=params.electricity[
                "tyndp_conventional_carriers"
            ],
            group_conventionals=params.electricity["group_tyndp_conventionals"],
            include_h2_fuel_cell=options["hydrogen_fuel_cell"],
            include_h2_turbine=options["hydrogen_turbine"],
        )
    )

    # Initialize variables that are conditionally assigned later
    pemmdb_capacities = None
    pemmdb_profiles = None
    tyndp_nuclear_profiles = None
    smr_capacities = None
    h2_storage_capacities = None
    synfuel_capacities = None
    synfuel_generators = None
    p2g_shares = None

    # Read in PEMMDB data and availability profiles
    enable_pemmdb_caps = params.electricity["pemmdb_capacities"]["enable"]
    if enable_pemmdb_caps:
        pemmdb_capacities = _fill_other_non_res_efficiency(
            pemmdb_capacities=pd.read_csv(inputs.pemmdb_capacities).set_index("bus"),
            costs=costs,
            group_conventionals=params.electricity["group_tyndp_conventionals"],
        )
        pemmdb_profiles = xr.open_dataset(inputs.pemmdb_profiles).to_dataframe()
    if tyndp_nuclear_profiles_fn := inputs.tyndp_nuclear_profiles:
        tyndp_nuclear_profiles = pd.read_csv(
            tyndp_nuclear_profiles_fn, index_col=0, parse_dates=True
        )

    conventional_generation = {
        generator: carrier
        for generator, carrier in options["conventional_generation"].items()
        if generator in params.electricity["conventional_carriers"]
    }

    add_generation(
        n=n,
        costs=costs,
        pop_layout=pop_layout,
        conventionals=conventional_generation,
        tyndp_conventionals=tyndp_conventional_dict,
        spatial=spatial,
        options=options,
        cf_industry=cf_industry,
        pemmdb_capacities=pemmdb_capacities,
        cost_factors=_marginal_cost_factors(
            params.adjustments["sector"], investment_year
        ),
    )

    if tyndp_hydro := [c for c in tyndp_renewable_carriers if c.startswith("hydro")]:
        add_hydro_tyndp(
            n=n,
            costs=costs,
            tyndp_hydro=tyndp_hydro,
        )

    if "other-res" in tyndp_renewable_carriers:
        add_other_res_tyndp(
            n=n,
            costs=costs,
            pop_layout=pop_layout,
            spatial=spatial,
            options=options,
        )

    add_h2_gas_infrastructure(
        n=n,
        costs=costs,
        pop_layout=pop_layout,
        h2_cavern_file=inputs.h2_cavern,
        h2_pipes_file=inputs.h2_grid_tyndp,
        cavern_types=options["hydrogen_underground_storage_locations"],
        clustered_gas_network_file=inputs.clustered_gas_network,
        gas_input_nodes=gas_input_nodes,
        spatial=spatial,
        options=options,
        h2_demand_z1_file=inputs.h2_demand_z1,
        h2_demand_z2_file=inputs.h2_demand_z2,
        smr_fn=inputs.get("tyndp_smr"),
        p2g_shares_fn=inputs.get("p2g_shares"),
        h2_storages_fn=inputs.get("tyndp_h2_storages"),
        tyndp_stores=params.electricity["tyndp_stores"],
        pemmdb_capacities=pemmdb_capacities,
    )

    if options["synfuels_tyndp"]["enable"]:
        synfuel_generators = pd.read_csv(inputs.synfuel_generators_tyndp, index_col=0)

    if options["h2_topology_tyndp"] and options["synfuels_tyndp"]["enable"]:
        synfuels = options["synfuels_tyndp"]["carriers"]
        synfuel_demand = (
            pd.read_csv(inputs.synfuel_demand_tyndp, index_col=0, parse_dates=True)
            .reindex(n.snapshots)
            .rename(columns={fuel.replace("-", "_"): fuel for fuel in synfuels})
        )
        add_synfuels_tyndp(
            n=n,
            costs=costs,
            demand=synfuel_demand,
            generators=synfuel_generators,
            carriers=synfuels,
            spatial=spatial,
            nyears=nyears,
            beccs_scope=(
                options["eu27_to_model_scope"]["co2 sequestration beccs"][
                    investment_year
                ]
                if options["eu27_to_model_scope"]
                else 1.0
            ),
        )

    # Hydrogen already implemented in add_h2_gas_infrastructure
    extendable_carriers = params.electricity["extendable_carriers"]
    extendable_storageunits = set(extendable_carriers["StorageUnit"]) - {"H2"}
    extendable_stores = set(extendable_carriers["Store"]) - {"H2"}

    electricity_buses_i = n.buses.index.intersection(pop_layout.index)

    attach_storageunits(
        n=n,
        costs=costs,
        buses_i=electricity_buses_i,
        extendable_carriers=sorted(extendable_storageunits),
        max_hours=params.electricity["max_hours"],
    )

    attach_stores(
        n=n,
        costs=costs,
        buses_i=electricity_buses_i,
        extendable_carriers=sorted(extendable_stores),
        tyndp_stores=params.electricity["tyndp_stores"],
    )

    if options["h2_topology_tyndp"]:
        smr_capacities = pd.read_csv(inputs.tyndp_smr, index_col=0)
        h2_storage_capacities = pd.read_csv(inputs.tyndp_h2_storages)
        p2g_shares = pd.read_csv(inputs.p2g_shares)
        if options["synfuels_tyndp"]["enable"]:
            synfuel_capacities = pd.read_csv(inputs.synfuel_links_tyndp, index_col=0)

    if enable_pemmdb_caps or options["h2_topology_tyndp"]:
        add_existing_tyndp_capacities(
            n=n,
            pemmdb_capacities=pemmdb_capacities,
            pemmdb_profiles=pemmdb_profiles,
            smr_capacities=smr_capacities,
            h2_storage_capacities=h2_storage_capacities,
            synfuel_capacities=synfuel_capacities,
            synfuel_carriers=options["synfuels_tyndp"]["carriers"],
            p2g_shares=p2g_shares,
            tyndp_renewable_carriers=tyndp_renewable_carriers,
            tyndp_conventional_thermals=tyndp_conventional_thermals,
            h2_topology_tyndp=options["h2_topology_tyndp"],
            smr_ramp_limits=options["smr_ramp_limits_tyndp"],
            tyndp_stores=params.electricity["tyndp_stores"],
            costs=costs,
            profiles_pecd=profiles_pecd,
            nuclear_profiles=tyndp_nuclear_profiles,
            hydro_inflows_fn=inputs.pecd_hydro_profile,
            hydro_constraints_fn=inputs.get("hydro_constraints_tyndp"),
            extendable_carriers=params.electricity["extendable_carriers"],
            investment_year=current_horizon,
            enable_pemmdb_caps=enable_pemmdb_caps,
            group_conventionals=params.electricity["group_tyndp_conventionals"],
            must_run_penalty=params.conventional["tyndp_must_run_penalty"],
        )

    if (
        options["h2_topology_tyndp"]
        and options["synfuels_tyndp"]["enable"]
        and options["synfuels_tyndp"]["domestic_share"]
    ):
        add_synfuel_domestic_share(
            n=n,
            shares={
                fuel: years[current_horizon]
                for fuel, years in options["synfuels_tyndp"]["domestic_share"].items()
            },
        )

    if options["lignite_price_regions_tyndp"]:
        add_regional_lignite_tyndp(
            n=n,
            costs=costs,
            pop_layout=pop_layout,
            regions=options["lignite_price_regions_tyndp"],
        )

    if options["gas_demand_exogenously"]:
        attach_gas_load(
            n=n,
            gas_demand_fn=inputs.gas_demand,
            options=options,
            costs=costs,
            spatial=spatial,
        )

    if tyndp_scenario:
        add_hybrid_heating_tyndp(
            n=n,
            costs=costs,
            cop_profiles_file=inputs.cop_profiles,
            thermal_demand_files={
                "CH4": inputs.thermal_demand_ch4,
                "H2": inputs.thermal_demand_h2,
            },
            hybrid_heating_boilers_file=inputs.hybrid_heating_boilers,
            spatial=spatial,
        )

    if options["transport"] and not tyndp_scenario:
        add_land_transport(
            n=n,
            costs=costs,
            transport_demand_file=inputs.transport_demand,
            transport_data_file=inputs.transport_data,
            avail_profile_file=inputs.avail_profile,
            dsm_profile_file=inputs.dsm_profile,
            temp_air_total_file=inputs.temp_air_total,
            cf_industry=cf_industry,
            options=options,
            spatial=spatial,
            investment_year=current_horizon,
            nodes=spatial.nodes,
        )

    if options["heating"]:
        add_heat(
            n=n,
            costs=costs,
            cop_profiles_file=inputs.cop_profiles,
            direct_heat_source_utilisation_profile_file=inputs.direct_heat_source_utilisation_profiles,
            hourly_heat_demand_total_file=inputs.hourly_heat_demand_total,
            ptes_e_max_pu_file=inputs.ptes_e_max_pu_profiles,
            ates_e_nom_max=inputs.ates_potentials,
            ates_capex_as_fraction_of_geothermal_heat_source=options[
                "district_heating"
            ]["ates"]["capex_as_fraction_of_geothermal_heat_source"],
            ates_marginal_cost_charger=options["district_heating"]["ates"][
                "marginal_cost_charger"
            ],
            ates_recovery_factor=options["district_heating"]["ates"]["recovery_factor"],
            enable_ates=options["district_heating"]["ates"]["enable"],
            ptes_direct_utilisation_profile=inputs.ptes_direct_utilisation_profiles,
            district_heat_share_file=inputs.district_heat_share,
            solar_thermal_total_file=inputs.solar_thermal_total,
            retro_cost_file=inputs.retro_cost,
            floor_area_file=inputs.floor_area,
            heat_source_profile_files={
                source: inputs[source]
                for source in params.limited_heat_sources
                if source in inputs.keys()
            },
            heat_dsm_profile_file=inputs.heat_dsm_profile,
            params=params,
            pop_weighted_energy_totals=pop_weighted_energy_totals,
            heating_efficiencies=heating_efficiencies,
            pop_layout=pop_layout,
            spatial=spatial,
            options=options,
            investment_year=current_horizon,
        )

    if options["biomass"]:
        add_biomass(
            n=n,
            costs=costs,
            options=options,
            spatial=spatial,
            cf_industry=cf_industry,
            pop_layout=pop_layout,
            biomass_potentials_file=inputs.biomass_potentials,
            nhours=nhours,
            investment_year=current_horizon,
            biomass_transport_costs_file=inputs.biomass_transport_costs,
            nyears=nyears,
        )

    if options["biomass_to_liquid_production"]:
        n.add(
            "GlobalConstraint",
            "biomass_to_liquid_production",
            type="biomass_to_liquid",
            sense="<=",
            constant=get(options["biomass_to_liquid_production"], investment_year)
            * (
                options["eu27_to_model_scope"]["solid biomass"][investment_year]
                if options["eu27_to_model_scope"]
                else 1
            )
            * nyears
            * 1e6,
        )

    if options["ammonia"]:
        add_ammonia(n, costs, pop_layout, spatial, cf_industry)

    if options["methanol"]:
        add_methanol(n, costs, options=options, spatial=spatial, pop_layout=pop_layout)

    if options["industry"]:
        add_industry(
            n=n,
            costs=costs,
            industrial_demand_file=inputs.industrial_demand,
            pop_layout=pop_layout,
            pop_weighted_energy_totals=pop_weighted_energy_totals,
            options=options,
            spatial=spatial,
            cf_industry=cf_industry,
            investment_year=current_horizon,
        )

    if options["shipping"]:
        add_shipping(
            n=n,
            costs=costs,
            shipping_demand_file=inputs.shipping_demand,
            pop_layout=pop_layout,
            pop_weighted_energy_totals=pop_weighted_energy_totals,
            options=options,
            spatial=spatial,
            investment_year=current_horizon,
        )

    if options["aviation"]:
        add_aviation(
            n=n,
            costs=costs,
            pop_layout=pop_layout,
            pop_weighted_energy_totals=pop_weighted_energy_totals,
            options=options,
            spatial=spatial,
        )

    if options["heating"]:
        if options["h2_topology_tyndp"]:
            logger.warning(
                "Using industrial waste heat not yet compatible with TYNDP H2 topology."
            )
        else:
            add_waste_heat(n, costs, options, cf_industry)

    if options["agriculture"]:
        add_agriculture(
            n,
            costs,
            pop_layout,
            pop_weighted_energy_totals,
            current_horizon,
            options,
            spatial,
        )

    if options["dac"]:
        add_dac(n, costs, spatial)

    if not options["electricity_transmission_grid"]:
        decentral(n)

    if not options["H2_network"]:
        remove_h2_network(n)

    if options["co2_network"]:
        add_co2_network(
            n,
            costs,
            co2_network_cost_factor=options["co2_network_cost_factor"],
            co2_liquefaction=options["co2_network_liquefaction"],
        )

    if options["allam_cycle_gas"]:
        add_allam_gas(n, costs, pop_layout=pop_layout, spatial=spatial)

    if options["electricity_distribution_grid"]:
        insert_electricity_distribution_grid(
            n=n,
            costs=costs,
            options=options,
            pop_layout=pop_layout,
            solar_rooftop_potentials_fn=inputs.solar_rooftop_potentials,
            ext_stores=extendable_stores,
            tyndp_scenario=tyndp_scenario,
            wheeling_charges_fn=inputs.get("wheeling_charges", ""),
            prosumer_demand_fn=inputs.get("elec_demand_prosumer_tyndp", ""),
            prosumer_btm_demand_fn=inputs.get("elec_demand_prosumer_btm_tyndp", ""),
        )

    if tyndp_scenario:
        add_ev_tyndp(
            n,
            ev_demand_fn=inputs.ev_demand,
            ev_fleets_fn=inputs.ev_fleets,
            avail_profile_fn=inputs.avail_profile_tyndp,
            dsm_profile_fn=inputs.dsm_profile_tyndp,
            dsm=options["bev_dsm"],
            v2g=options["v2g"],
        )
        add_land_transport_oil_tyndp(
            n=n,
            costs=costs,
            spatial=spatial,
            options=options,
            cf_industry=cf_industry,
            demand=options["land_transport_oil_demand_tyndp"][investment_year],
        )

    if tyndp_scenario and params.hurdle_costs:
        add_hurdle_costs_tyndp(n, params.hurdle_costs)

    if options["enhanced_geothermal"].get("enable", False):
        logger.info("Adding Enhanced Geothermal Systems (EGS).")
        add_enhanced_geothermal(
            n,
            costs=costs,
            costs_config=params.costs,
            egs_potentials=inputs.egs_potentials,
            egs_overlap=inputs.egs_overlap,
            egs_config=options["enhanced_geothermal"],
            spatial=spatial,
            egs_capacity_factors=inputs.egs_capacity_factors,
        )

    if options["imports"]["enable"]:
        add_import_options(
            n=n,
            costs=costs,
            options=options,
            spatial=spatial,
            gas_input_nodes=gas_input_nodes,
            h2_imports_tyndp_fn=inputs.h2_imports_tyndp,
            h2_import_profiles_tyndp_fn=inputs.h2_import_profiles_tyndp,
            synfuel_generators=synfuel_generators,
        )

    if options["gas_distribution_grid"]:
        insert_gas_distribution_costs(n, costs, options=options)

    if options["electricity_grid_connection"]:
        add_electricity_grid_connection(n, costs)

    for k, v in options["transmission_efficiency"].items():
        if k in options["transmission_efficiency"]["enable"]:
            lossy_bidirectional_links(n, k, v)

    # Workaround: Remove lines with conflicting (and unrealistic) properties
    # cf. https://github.com/PyPSA/pypsa-eur/issues/444
    if params.transmission_losses:
        idx = n.lines.query("num_parallel == 0").index
        logger.info(
            f"Removing {len(idx)} line(s) with properties conflicting with transmission losses functionality."
        )
        n.remove("Line", idx)

    first_year_myopic = (
        foresight in ["myopic", "perfect"] and params.horizons[0] == current_horizon
    )
    if options["cluster_heat_buses"] and not first_year_myopic:
        cluster_heat_buses(n)

    logger.info("Completed sector components")
