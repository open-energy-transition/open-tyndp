# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT
"""
Calculate CBA indicators by comparing reference and project scenarios.

This script computes the B1 indicator (operational cost difference)
and other CBA metrics by analyzing the solved networks for reference and project
cases.

PINT (Put In at a Time):

- Reference: Network WITHOUT any projects
- Project: Network WITH the specific project added
- B1 = OPEX(reference) - OPEX(with project)

TOOT (Take Out One at a Time):

- Reference: Network WITH all projects (current plan)
- Project: Network WITHOUT the specific project (removed)
- B1 = OPEX(without project) - OPEX(reference)


References:

- [CBA guidelines](https://eepublicdownloads.blob.core.windows.net/public-cdn-container/clean-documents/news/2024/entso-e_4th_CBA_Guideline_240409.pdf), section 3.2.2: TOOT and PINT, page 23-24
- [CBA implementation guidelines](https://eepublicdownloads.blob.core.windows.net/public-cdn-container/tyndp-documents/TYNDP2024/foropinion/CBA_Implementation_Guidelines.pdf), section 5.1: B1 - SEW, page 58-59
- JRC, Electricity storage CBA methodology under the TEN-E Regulation (EU) 2022/869, section 3.1.9: B9 - Generation capacity deferral
- JRC, Electricity storage CBA methodology under the TEN-E Regulation (EU) 2022/869, section 3.1.10: B10 - Transmission capacity deferral

"""  # noqa: D412

import logging
from pathlib import Path

import numpy as np
import pandas as pd
import pypsa

from scripts._helpers import configure_logging, set_scenario_config
from scripts.add_electricity import calculate_annuity
from scripts.cba._helpers import get_storage_attrs
from scripts.cba.prepare_project import load_method
from scripts.prepare_sector_network import get
from scripts.sb._helpers import get_version

logger = logging.getLogger(__name__)

HYDRO_INFLOW_SUFFIX = "-inflows"

INDICATOR_UNITS = {
    "B1_total_system_cost_change": "Meuro/year",
    "cost_reference": "Meuro/year",
    "capex_reference": "Meuro/year",
    "opex_reference": "Meuro/year",
    "cost_project": "Meuro/year",
    "capex_project": "Meuro/year",
    "opex_project": "Meuro/year",
    "capex_change": "Meuro/year",
    "opex_change": "Meuro/year",
    "B2a_co2_variation": "t/year",
    "co2_ets_price": "EUR/t",
    "co2_societal_cost": "EUR/t",
    "B2a_societal_cost_variation": "Meuro/year",
    "B3a_res_capacity_change": "MW",
    "B3_res_generation_change": "MWh/year",
    "B3_annual_avoided_curtailment": "MWh/year",
    "B3_res_generation_change_with_spillage": "MWh/year",
    "B3_annual_avoided_curtailment_with_spillage": "MWh/year",
    "B4a_nox": "ton/year",
    "B4b_nh3": "ton/year",
    "B4c_sox": "ton/year",
    "B4d_pm25": "ton/year",
    "B4e_pm10": "ton/year",
    "B4f_nmvoc": "ton/year",
}

CARRIER_TO_EMISSION_FACTORS = {
    "gas": ("Gas", "Gas biofuel"),
    "coal": ("Hard coal", "Hard Coal biofuel"),
    "lignite": ("Lignite", "Lignite biofuel"),
    "uranium": ("Nuclear", None),
    "oil": ("Light Oil", "Light Oil biofuel"),  # all oil fuels have same factors
}


def _apply_original_costs(n, remove_noisy_costs: bool) -> None:
    if not remove_noisy_costs:
        return
    for c in n.components:
        if "marginal_cost_original" in c.static:
            mask = c.static["marginal_cost_original"].notna()
            c.static.loc[mask, "marginal_cost"] = c.static.loc[
                mask, "marginal_cost_original"
            ].astype(c.static["marginal_cost"].dtype)

    for c in n.components[["Line", "Link"]]:
        if "capital_cost_original" in c.static:
            mask = c.static["capital_cost_original"].notna()
            c.static.loc[mask, "capital_cost"] = c.static.loc[
                mask, "capital_cost_original"
            ].astype(c.static["capital_cost"].dtype)


def calculate_total_system_cost(
    n: pypsa.Network, remove_noisy_costs: bool = False
) -> dict:
    """
    Calculate total annualized system cost using PyPSA built-in statistics.

    This implementation handles:
    - Annualized capital costs
    - Time-aggregated operational costs, excluding wheeling charges of the
      "electricity distribution grid" links (network tariffs are transfers
      between consumers and DSOs, not a welfare cost); the use-of-system
      charges on "BEV charger" and "V2G" links remain included
    - All component types (generators, links, storage, etc.)

    Parameters
    ----------
    n : pypsa.Network
        PyPSA network (must be solved).
    remove_noisy_costs : bool, optional
        Whether to remove noisy costs before calculation. Default is False.

    Returns
    -------
    dict
        Dictionary with keys total, capex, and opex (all in MEur).
    """
    if not n.is_solved:
        raise ValueError("Network must be solved before calculating costs")

    _apply_original_costs(n, remove_noisy_costs)

    capex = n.statistics.capex().sum() / 1e6
    opex = (
        n.statistics.opex(aggregate_time="sum", nice_names=False)
        .drop("electricity distribution grid", level="carrier")
        .sum()
        / 1e6
    )
    total = capex + opex
    return {
        "total": total,
        "capex": capex,
        "opex": opex,
    }


def difference_by_method(reference: float, project: float, method: str) -> float:
    """
    Calculate differences for indicator values by method (TOOT / PINT).

    This maintains consistency in sign conventions across indicators (B2 and B4), for example.

    - PINT: reference is without project, project is with project, so difference = reference - project
    - TOOT: reference is with project, project is without project, so difference = project - reference

    Using this method, for the B2 and B4 indicators, a positive difference will always indicate a beneficial
    impact of the project (e.g. emissions reduction, even if the reference and project are swapped
    between TOOT and PINT).

    Parameters
    ----------
    reference : float
        The value from the reference scenario.
    project : float
        The value from the project scenario.
    method : str
        The CBA method being used, either "pint" or "toot".

    Returns
    -------
    float
        The calculated difference according to the method's sign convention.
    """
    if method == "pint":
        return reference - project
    return project - reference


def _normalize_conventional_carrier(carrier: str) -> str:
    """
    Map carrier aliases to the conventional fuel names used in CBA.

    This maps all the oil carriers (such as "oil-light", "oil-heavy", and "oil-shale") to "oil" to use the same emission factors, while keeping other carriers unchanged.

    Parameters
    ----------
    carrier : str
        The original carrier name from the network.

    Returns
    -------
    str
        The normalized carrier name for matching with emission factors.
    """
    return "oil" if carrier.startswith("oil-") else carrier


def _get_snapshot_weightings(n: pypsa.Network) -> pd.Series:
    return n.snapshot_weightings.generators.reindex(n.snapshots).fillna(1.0)


def get_ac_electricity_producing_assets(n: pypsa.Network) -> pd.Series:
    """
    Get list of assets that produce electricity.

    Check energy balance on "AC" market buses and "low voltage" prosumer buses and
    keep generators and links with positive net balance. The balance of each asset
    is summed over both bus carriers, so each asset appears once. The
    "electricity distribution grid" links between market and prosumer buses only
    transport electricity and are excluded.

    Parameters
    ----------
    n : pypsa.Network
        PyPSA network object.

    Returns
    -------
    pandas.Series
        A Series containing the electricity-producing assets on AC and low voltage
        buses, indexed by component, name and carrier.
    """
    balance = n.statistics.energy_balance(
        nice_names=False,
        bus_carrier=["AC", "low voltage"],
        groupby=["name", "carrier"],
    ).drop("electricity distribution grid", level="carrier")
    balance = balance[balance > 0]

    assets = balance[
        balance.index.get_level_values("component").isin(["Generator", "Link"])
    ]
    return assets


def get_ac_energy_balance(
    n: pypsa.Network,
    assets: pd.Series,
    *,
    bus_carrier: str | None = None,
) -> pd.DataFrame:
    """
    Return energy balance for provided assets.

    Parameters
    ----------
    n : pypsa.Network
        PyPSA network object.
    assets : pandas.Series
        Assets for which to calculate energy balance.
    bus_carrier : str or None, optional
        If set, filter energy balance to this bus carrier (e.g. "co2"). Default is None.
    """
    balance = n.statistics.energy_balance(
        groupby_time=False,
        nice_names=False,
        bus_carrier=bus_carrier,
        groupby=["name", "carrier"],
    )

    return balance.reindex(assets.index).dropna(how="all")


def calculate_power_sector_co2_emissions(
    n: pypsa.Network, ac_assets: pd.Series | None = None
) -> float:
    """
    Calculate annual power-sector CO2 emissions for assets producing on AC and low voltage buses.

    Generators use carrier-specific `co2_emissions` intensities. Links use the
    explicit CO2 port flows of the electricity-producing asset.

    Parameters
    ----------
    n : pypsa.Network
        PyPSA network object.
    ac_assets : pandas.Series or None, optional
        Pre-filtered Series of electricity-producing assets on AC and low voltage buses.
        If not provided, it will be computed within the function.
        However, calculating it before calling this function can improve performance.
        Default is None.

    Returns
    -------
    float
        Total annual CO2 emissions.
    """
    if ac_assets is None:
        ac_assets = get_ac_electricity_producing_assets(n)
    weights = _get_snapshot_weightings(n)
    co2_balance = get_ac_energy_balance(n, ac_assets, bus_carrier="co2")
    co2_emissions_per_h = co2_balance.sum()
    total_emissions = co2_emissions_per_h.mul(weights).sum()

    return float(total_emissions)


def load_non_co2_emission_factors(path: str) -> pd.DataFrame:
    """
    Load non-CO2 emission factors from ENTSO-E data and compute mean values.

    Parameters
    ----------
    path : str
        Path to the CSV file containing non-CO2 emission factors.

    Returns
    -------
    pandas.DataFrame
        A DataFrame containing the mean non-CO2 emission factors (in kg/MWh) for each fuel type.
    """
    df = pd.read_csv(path, encoding="utf-8-sig")
    df = df[df["Fuel"].notna()]
    pollutant_cols = {
        "NOX emission factor": "B4a_nox",
        "NH3 emission factor": "B4b_nh3",
        "SO emission factor": "B4c_sox",
        "PM2.5 and smaller emission factor": "B4d_pm25",
        "PM10 emission factor": "B4e_pm10",
        "NMVOC emission factor": "B4f_nmvoc",
    }
    factors = pd.DataFrame(
        {
            key: pd.to_numeric(df[col], errors="coerce").fillna(0.0)
            for col, key in pollutant_cols.items()
        }
    )
    factors["Fuel"] = df["Fuel"]
    df_mean = factors.groupby("Fuel")[list(pollutant_cols.values())].mean()
    df_mean = df_mean * 3.6  # convert from kg/GJ to kg/MWh (1 MWh = 3.6 GJ)
    return df_mean


def calculate_res_capacity_per_carrier(
    n: pypsa.Network, res_carriers: list[str]
) -> pd.Series:
    """
    Calculate total RES capacity per carrier (MW) using optimal capacity.

    Only generators are considered, so that links and stores, e.g. of pumped
    hydro storage projects, are not counted as RES.

    Parameters
    ----------
    n : pypsa.Network
        PyPSA network object.
    res_carriers : list[str]
        Carriers of the RES generators.

    Returns
    -------
    pandas.Series
        A Series containing RES capacity per carrier (MW).
    """
    capacity = (
        n.statistics.optimal_capacity(components="Generator", nice_names=False)
        .groupby("carrier")
        .sum()
    )
    res_capacity = capacity.reindex(res_carriers).dropna()
    return res_capacity


def calculate_res_generation_per_carrier(
    n: pypsa.Network, res_carriers: list[str]
) -> pd.Series:
    """
    Calculate total RES generation per carrier (MWh/year) using energy balance.

    Only generators are considered, so that links and stores, e.g. of pumped
    hydro storage projects, are not counted as RES.

    Parameters
    ----------
    n : pypsa.Network
        PyPSA network object.
    res_carriers : list[str]
        Carriers of the RES generators.

    Returns
    -------
    pandas.Series
        A Series containing RES generation per carrier (MWh/year).
    """
    energy_balance = (
        n.statistics.energy_balance(
            components="Generator", aggregate_time="sum", nice_names=False
        )
        .groupby("carrier")
        .sum()
    )
    res_generation = energy_balance.reindex(res_carriers).dropna()
    return res_generation


def calculate_res_dump_per_carrier(
    n: pypsa.Network, res_carriers: list[str]
) -> pd.Series:
    """
    Calculate total RES dumped energy per carrier (MWh/year) using curtailment.

    Only generators are considered. Hydro spillage is the curtailment of the
    hydro inflow generators and is included if their carriers are passed.

    Parameters
    ----------
    n : pypsa.Network
        PyPSA network object.
    res_carriers : list[str]
        Carriers of the RES generators.

    Returns
    -------
    pandas.Series
        A Series containing RES dumped energy per carrier (MWh/year).
    """
    curtailed = (
        n.statistics.curtailment(components="Generator", nice_names=False)
        .groupby("carrier")
        .sum()
    )
    res_dump = curtailed.reindex(res_carriers).dropna()
    return res_dump


def get_co2_ets_price(n: pypsa.Network) -> float:
    """
    Retrieve the CO2 ETS price from the marginal cost of the ``co2 atmosphere`` store.

    The store carries the CO2 price of ``costs: emission_prices`` including any
    ``adjustments`` factor. The original marginal cost is used if noisy costs were added.

    Parameters
    ----------
    n : pypsa.Network
        Network containing the ``co2 atmosphere`` store.

    Returns
    -------
    float
        The CO2 ETS price in EUR/t.
    """
    costs = n.stores.reindex(columns=["marginal_cost_original", "marginal_cost"])
    return float(-costs.loc["co2 atmosphere"].dropna().iloc[0])


def interpret_b1(b1: float, method: str) -> tuple[bool, str]:
    """
    Return whether a project is beneficial and the interpretation of its B1 indicator.

    Parameters
    ----------
    b1 : float
        B1 indicator, positive if the project is beneficial.
    method : str
        Either "pint" or "toot".

    Returns
    -------
    tuple[bool, str]
        Whether the project is beneficial and the interpretation of B1.
    """
    is_beneficial = b1 > 0
    if method == "pint":
        if is_beneficial:
            return is_beneficial, (
                "The project reduces costs compared to the reference scenario without the project."
            )
        return is_beneficial, (
            "The project increases costs compared to the reference scenario without the project."
        )
    if is_beneficial:
        return is_beneficial, (
            "The project decreases costs compared to the reference scenario with all projects. Removing it increases costs."
        )
    return is_beneficial, (
        "The project increases costs compared to the reference scenario with all projects. Removing it decreases costs."
    )


def calculate_b1_indicator(
    n_reference: pypsa.Network,
    n_project: pypsa.Network,
    method: str = "pint",
    remove_noisy_costs: bool = False,
) -> tuple[dict, dict]:
    """
    Calculate B1 indicator.

    The interpretation depends on the method:
    - PINT: positive B1 means beneficial (project reduces costs)
    - TOOT: positive B1 means beneficial (removing project increases costs)

    Parameters
    ----------
    n_reference : pypsa.Network
        Reference network (solved).
    n_project : pypsa.Network
        Project network.
    method : str, optional
        Either "pint" or "toot". Default is "pint".
    remove_noisy_costs : bool, optional
        Whether to remove noisy costs before calculation. Default is False.

    Returns
    -------
    tuple[dict, dict]
        Tuple of (results, units) dictionaries with B1 and component costs.
    """
    # Calculate full cost breakdowns for reporting
    cost_reference = calculate_total_system_cost(n_reference, remove_noisy_costs)
    cost_project = calculate_total_system_cost(n_project, remove_noisy_costs)

    # For B1 calculation, use only OPEX
    if method == "pint":
        # PINT: positive B1 means beneficial (project reduces costs)
        # Reference is without project
        # Project is with project
        b1 = cost_reference["opex"] - cost_project["opex"]
    else:  # toot
        # TOOT: positive B1 means beneficial (removing project increases costs)
        # Reference is with all projects
        # Project is without project
        b1 = cost_project["opex"] - cost_reference["opex"]

    is_beneficial, interpretation = interpret_b1(b1, method)

    results = {
        "B1_total_system_cost_change": b1,
        "is_beneficial": is_beneficial,
        "interpretation": interpretation,
        "cost_reference": cost_reference["total"],
        "capex_reference": cost_reference["capex"],
        "opex_reference": cost_reference["opex"],
        "cost_project": cost_project["total"],
        "capex_project": cost_project["capex"],
        "opex_project": cost_project["opex"],
    }
    units = {
        "B1_total_system_cost_change": "Meuro/year",
        "cost_reference": "Meuro/year",
        "capex_reference": "Meuro/year",
        "opex_reference": "Meuro/year",
        "cost_project": "Meuro/year",
        "capex_project": "Meuro/year",
        "opex_project": "Meuro/year",
    }

    if method == "pint":
        results["capex_change"] = cost_reference["capex"] - cost_project["capex"]
        results["opex_change"] = cost_reference["opex"] - cost_project["opex"]
    else:  # toot
        results["capex_change"] = cost_project["capex"] - cost_reference["capex"]
        results["opex_change"] = cost_project["opex"] - cost_reference["opex"]

    units["capex_change"] = "Meuro/year"
    units["opex_change"] = "Meuro/year"

    return results, units


def calculate_b2_indicator(
    n_reference: pypsa.Network,
    n_project: pypsa.Network,
    method: str,
    co2_societal_costs: dict,
    co2_ets_price: float,
    ac_assets_reference: pd.Series | None = None,
    ac_assets_project: pd.Series | None = None,
) -> tuple[dict, dict]:
    """
    Calculate B2 indicator: change in CO2 emissions and societal cost.

    Returns totals for CO2 (t) and societal cost (EUR/year) for low/central/high
    societal cost assumptions.

    Parameters
    ----------
    n_reference : pypsa.Network
        Reference network.
    n_project : pypsa.Network
        Project network.
    method : str
        Either "pint" or "toot" (case-insensitive).
    co2_societal_costs : dict
        Dictionary with keys "low", "central", "high" for societal cost of CO2 in EUR/t.
    co2_ets_price : float
        The CO2 ETS price in EUR/t for the relevant planning horizon.
    ac_assets_reference : pandas.Series or None, optional
        Pre-filtered Series of electricity-producing assets on AC and low voltage buses for the reference network.
        If not provided, it will be computed within the function.
        Providing these can improve performance by avoiding redundant calculations.
        Default is None.
    ac_assets_project : pandas.Series or None, optional
        Pre-filtered Series of electricity-producing assets on AC and low voltage buses for the project network.
        If not provided, it will be computed within the function.
        Providing these can improve performance by avoiding redundant calculations.
        Default is None.

    Returns
    -------
    tuple[dict, dict]
        A tuple containing:
        - A dictionary with B2 indicators:
            - B2a_co2_variation (ktonnes/year)
            - co2_ets_price (EUR/t)
            - co2_societal_cost_low (EUR/t)
            - co2_societal_cost_central (EUR/t)
            - co2_societal_cost_high (EUR/t)
            - B2a_societal_cost_variation_{level} (Meuro/year), where the level is low, central, or high
    """

    co2_reference = calculate_power_sector_co2_emissions(
        n_reference, ac_assets=ac_assets_reference
    )
    co2_project = calculate_power_sector_co2_emissions(
        n_project, ac_assets=ac_assets_project
    )

    # co2_diff is avoided emissions: (positive = beneficial) for monetisation
    # co2_diff is calculating the difference of emissions without project minus with project, regardless of method
    co2_diff = difference_by_method(co2_reference, co2_project, method)

    co2_diff_ktonnes = co2_diff / 1000.0
    results = {
        "B2a_co2_variation": -co2_diff_ktonnes,  # Report B2a with guideline sign convention for CO2 variation
        "co2_ets_price": co2_ets_price,
        "co2_societal_cost_low": co2_societal_costs["low"],
        "co2_societal_cost_central": co2_societal_costs["central"],
        "co2_societal_cost_high": co2_societal_costs["high"],
    }
    units = {
        "B2a_co2_variation": "ktonnes/year",
        "co2_ets_price": "EUR/t",
        "co2_societal_cost_low": "EUR/t",
        "co2_societal_cost_central": "EUR/t",
        "co2_societal_cost_high": "EUR/t",
    }

    for level in ["low", "central", "high"]:
        b2_val = co2_diff * (co2_societal_costs[level] - co2_ets_price)
        results[f"B2a_societal_cost_variation_{level}"] = b2_val / 1e6
        units[f"B2a_societal_cost_variation_{level}"] = "Meuro/year"

    return results, units


def calculate_b3_indicator(
    n_reference: pypsa.Network,
    n_project: pypsa.Network,
    method: str,
    res_carriers: list[str],
) -> tuple[dict, dict]:
    """
    Calculate B3 indicator: change in RES capacity (MW) and generation (MWh/year).

    Parameters
    ----------
    n_reference : pypsa.Network
        Reference network.
    n_project : pypsa.Network
        Project network.
    method : str
        Either "pint" or "toot" (case-insensitive).
    res_carriers : list[str]
        Carriers of the RES generators.

    Returns
    -------
    tuple[dict, dict]
        Dictionary with B3 indicators:
        - B3a_res_capacity_change
        - B3_res_generation_change: excluding hydro
        - B3_annual_avoided_curtailment: dumped RES energy without the project
          minus with the project, excluding hydro. If positive, the project
          reduces curtailment.
        - B3_res_generation_change_with_spillage and
          B3_annual_avoided_curtailment_with_spillage: same as above, but also
          counting run-of-river and the hydro inflow generators, whose
          curtailment is the spillage.
    """
    n_with, n_without = (
        (n_project, n_reference) if method == "pint" else (n_reference, n_project)
    )

    capacity_with = calculate_res_capacity_per_carrier(n_with, res_carriers)
    capacity_without = calculate_res_capacity_per_carrier(n_without, res_carriers)
    results = {"B3a_res_capacity_change": capacity_with.sum() - capacity_without.sum()}
    units = {"B3a_res_capacity_change": "MW"}

    non_hydro_carriers = [c for c in res_carriers if not c.startswith("hydro")]
    inflow_carriers = [f"{c}{HYDRO_INFLOW_SUFFIX}" for c in res_carriers]
    for suffix, carriers in [
        ("", non_hydro_carriers),
        ("_with_spillage", res_carriers + inflow_carriers),
    ]:
        generation_with = calculate_res_generation_per_carrier(n_with, carriers)
        generation_without = calculate_res_generation_per_carrier(n_without, carriers)
        dump_with = calculate_res_dump_per_carrier(n_with, carriers)
        dump_without = calculate_res_dump_per_carrier(n_without, carriers)

        generation_key = f"B3_res_generation_change{suffix}"
        curtailment_key = f"B3_annual_avoided_curtailment{suffix}"
        results[generation_key] = (
            generation_with.sum() - generation_without.sum()
        ) / 1000.0
        results[curtailment_key] = (dump_without.sum() - dump_with.sum()) / 1000.0
        units[generation_key] = "GWh/year"
        units[curtailment_key] = "GWh/year"

    return results, units


def calculate_b4_indicator(
    n_reference: pypsa.Network,
    n_project: pypsa.Network,
    method: str,
    emission_factors: pd.DataFrame,
    conventional_carriers: list[str],
    ac_assets_reference: pd.Series | None = None,
    ac_assets_project: pd.Series | None = None,
) -> tuple[dict, dict]:
    """
    Calculate B4 indicator: non-CO2 emissions (ton/year).

    Parameters
    ----------
    n_reference : pypsa.Network
        Reference network.
    n_project : pypsa.Network
        Project network.
    method : str
        Either "pint" or "toot" (case-insensitive).
    emission_factors : pd.DataFrame
        DataFrame with non-CO2 emission factors (kg/MWh) indexed by carrier.
    ac_assets_reference : pandas.Series or None, optional
        Pre-filtered Series of electricity-producing assets on AC and low voltage buses for the reference network.
        Default is None.
    ac_assets_project : pandas.Series or None, optional
        Pre-filtered Series of electricity-producing assets on AC and low voltage buses for the project network.
        Default is None.

    Returns
    -------
    tuple[dict, dict]
        Tuple of (results, units) dictionaries with B4 indicators for each pollutant:
        - B4{sub}_{pollutant}
    """

    pollutant_keys = list(emission_factors.columns)
    conventional_carriers = sorted(
        {_normalize_conventional_carrier(carrier) for carrier in conventional_carriers}
    )

    ref_emissions = {key: 0.0 for key in pollutant_keys}
    proj_emissions = {key: 0.0 for key in pollutant_keys}

    def factors_for_fuel(carrier: str) -> tuple[pd.Series, pd.Series | None]:
        if carrier not in CARRIER_TO_EMISSION_FACTORS:
            raise ValueError(
                f"Carrier '{carrier}' missing in CARRIER_TO_EMISSION_FACTORS"
            )
        regular_fuel, biofuel = CARRIER_TO_EMISSION_FACTORS[carrier]

        fuel_key = str(regular_fuel).strip()
        if fuel_key not in emission_factors.index:
            raise ValueError(f"No emission factors found for fuel '{regular_fuel}'")
        regular_factors = emission_factors.loc[fuel_key]

        biofuel_factors = None
        if biofuel:
            biofuel_key = str(biofuel).strip()
            if biofuel_key not in emission_factors.index:
                raise ValueError(f"No emission factors found for fuel '{biofuel}'")
            biofuel_factors = emission_factors.loc[biofuel_key]

        return regular_factors, biofuel_factors

    factors_by_fuel = {
        carrier: factors_for_fuel(carrier) for carrier in conventional_carriers
    }
    for network, assets, emissions in [
        (n_reference, ac_assets_reference, ref_emissions),
        (n_project, ac_assets_project, proj_emissions),
    ]:
        if assets is None:
            assets = get_ac_electricity_producing_assets(network)
        weights = _get_snapshot_weightings(network)

        for fuel in conventional_carriers:
            bal = get_ac_energy_balance(network, assets, bus_carrier=fuel)

            # function to check if component is biofuel/biomass/biogas
            is_bio = bal.index.get_level_values("name").astype(str).str.contains(
                "bio", case=False, na=False
            ) | bal.index.get_level_values("carrier").astype(str).str.contains(
                "bio", case=False, na=False
            )

            fuel_use = -bal.clip(
                upper=0.0
            )  # convert negative consumption values to positive
            regular_use = fuel_use.loc[
                ~is_bio
            ].sum()  # sum non-biomass fuel consumption
            bio_use = fuel_use.loc[is_bio].sum()  # sum biomass fuel consumption

            regular_total = regular_use.mul(weights).sum()
            bio_total = bio_use.mul(weights).sum()
            regular_factors, bio_factors = factors_by_fuel[fuel]

            for pollutant_key, kg_value in regular_factors.items():
                emissions[pollutant_key] += float(regular_total) * kg_value
            if bio_factors is not None:
                for pollutant_key, kg_value in bio_factors.items():
                    emissions[pollutant_key] += float(bio_total) * kg_value

    results = {}
    units = {}
    for pollutant_key in pollutant_keys:
        ref_val = ref_emissions.get(pollutant_key, 0.0)
        proj_val = proj_emissions.get(pollutant_key, 0.0)
        diff = difference_by_method(ref_val, proj_val, method)
        # Convert kg to tons
        results[pollutant_key] = (
            -diff / 1000.0
        )  # report indicators to align with guideline sign convention (negative means reduction in emissions)
        units[pollutant_key] = "ton/year"

    return results, units


def calculate_residual_load(
    n: pypsa.Network, bus: str, res_carriers: list[str]
) -> pd.Series:
    """
    Calculate the residual load (MW) at a bus.

    The residual load is the load minus the available variable RES generation
    at the bus, its RES buses (AC_SRES, AC_DRES) and its low voltage (prosumer)
    bus. Available RES (before curtailment) is used, so the result does not
    depend on the dispatch.

    Parameters
    ----------
    n : pypsa.Network
        PyPSA network (solved).
    bus : str
        Electricity bus of the project's bidding zone.
    res_carriers : list[str]
        Carriers of the variable RES generators.

    Returns
    -------
    pd.Series
        Residual load per snapshot (MW).
    """
    buses = n.buses.index[
        (n.buses.location == bus)
        & n.buses.carrier.isin(["AC", "AC_SRES", "AC_DRES", "low voltage"])
    ]
    load = n.loads_t.p.loc[:, n.loads.bus.isin(buses)].sum(axis=1)
    res = n.generators.index[
        n.generators.bus.isin(buses) & n.generators.carrier.isin(res_carriers)
    ]
    p_max_pu = n.get_switchable_as_dense("Generator", "p_max_pu")[res]
    return load - (p_max_pu * n.generators.p_nom[res]).sum(axis=1)


def calculate_peaker_annualised_cost(costs: pd.DataFrame, technology: str) -> float:
    """
    Calculate the annualised investment and fixed O&M cost of a peaking unit.

    Parameters
    ----------
    costs : pd.DataFrame
        Processed cost data indexed by technology.
    technology : str
        Technology used as best new entrant peaking unit.

    Returns
    -------
    float
        Annualised cost (EUR/MW/year).
    """
    tech = costs.loc[technology]
    annuity = calculate_annuity(tech["lifetime"], tech["discount rate"])
    return float((annuity + tech["FOM"] / 100) * tech["investment"])


def calculate_b9_indicator(
    n_reference: pypsa.Network,
    n_project: pypsa.Network,
    method: str,
    storage_project: pd.Series,
    project_code: str,
    res_carriers: list[str],
    capacity_credit: list[tuple[float, float]],
    peaker_cost: float,
    peak_hours: float,
) -> tuple[dict, dict]:
    """
    Calculate B9 indicator: generation capacity deferral of a storage project.

    The peak hours are the ``peak_hours`` highest residual-load hours at the
    project's bus in the network without the project. They are the same in
    both networks, because the residual load does not include the project.
    The deferred capacity is the average net discharge of the project in
    these hours, capped by the firm capacity (capacity credit by storage
    duration x discharge capacity) and clipped at zero. It is monetised with
    the annualised cost of the best new entrant peaking unit.

    Parameters
    ----------
    n_reference : pypsa.Network
        Reference network.
    n_project : pypsa.Network
        Project network.
    method : str
        Either "pint" or "toot".
    storage_project : pd.Series
        Row from storage_projects with columns bus, p_nom_discharge and e_nom_gwh.
    project_code : str
        Project code (e.g. "s1004").
    res_carriers : list[str]
        Carriers of the variable RES generators.
    capacity_credit : list[tuple[float, float]]
        Pairs of storage duration (h) and capacity credit (p.u.), linearly
        interpolated.
    peaker_cost : float
        Annualised cost of the best new entrant peaking unit (EUR/MW/year).
    peak_hours : float
        Number of highest residual-load hours per year.

    Returns
    -------
    tuple[dict, dict]
        Tuple of (results, units) dictionaries with B9 indicators.
    """
    bus = storage_project["bus"]
    link_prefix = f"{bus} cba {project_code} "
    n_with_project = n_project if method == "pint" else n_reference
    n_without_project = n_reference if method == "pint" else n_project
    if not n_with_project.links.index.str.startswith(link_prefix).any():
        raise ValueError(f"No links of project {project_code} at bus {bus}.")

    weights = n_without_project.snapshot_weightings.generators
    residual_load = calculate_residual_load(n_without_project, bus, res_carriers)
    hours = get_peak_hours(residual_load, weights, peak_hours)
    injection = calculate_project_injection(n_with_project, bus, link_prefix)
    discharge = float(np.average(injection[hours], weights=weights[hours]))

    p_nom_discharge = float(storage_project["p_nom_discharge"])
    duration = float(storage_project["e_nom_gwh"]) * 1e3 / p_nom_discharge
    credit = float(np.interp(duration, *zip(*sorted(capacity_credit))))
    firm_capacity = credit * p_nom_discharge
    deferred_capacity = max(0.0, min(firm_capacity, discharge))

    results = {
        "B9_capacity_credit": credit,
        "B9_model_capacity_credit": discharge / p_nom_discharge,
        "B9_firm_capacity": firm_capacity,
        "B9_peak_hours_discharge": discharge,
        "B9a_deferred_capacity": deferred_capacity,
        "peaker_annualised_cost": peaker_cost,
        "B9_generation_capacity_deferral": deferred_capacity * peaker_cost / 1e6,
    }
    units = {
        "B9_capacity_credit": "p.u.",
        "B9_model_capacity_credit": "p.u.",
        "B9_firm_capacity": "MW",
        "B9_peak_hours_discharge": "MW",
        "B9a_deferred_capacity": "MW",
        "peaker_annualised_cost": "EUR/MW/year",
        "B9_generation_capacity_deferral": "Meuro/year",
    }
    return results, units


def get_peak_hours(
    series: pd.Series, weights: pd.Series, peak_hours: float
) -> pd.Index:
    """
    Get the snapshots with the highest values, up to a number of hours.

    Snapshots are added from the highest value down until their weightings
    add up to ``peak_hours``. The last snapshot is the one that reaches it.

    Parameters
    ----------
    series : pd.Series
        Values per snapshot, e.g. load (MW).
    weights : pd.Series
        Snapshot weightings (h).
    peak_hours : float
        Number of hours.

    Returns
    -------
    pd.Index
        Snapshots of the peak hours, highest value first.
    """
    ranked = series.sort_values(ascending=False).index
    return ranked[weights[ranked].cumsum().shift(fill_value=0) < peak_hours]


def calculate_project_injection(
    n: pypsa.Network, bus: str, link_prefix: str
) -> pd.Series:
    """
    Calculate the net injection (MW) of the project links at a bus.

    The net injection is the discharging minus the charging of the project
    links, so it is positive when the storage feeds the bus.

    Parameters
    ----------
    n : pypsa.Network
        PyPSA network (solved).
    bus : str
        Electricity bus of the project.
    link_prefix : str
        Name prefix of the project links, "{bus} cba {project_code} ".

    Returns
    -------
    pd.Series
        Net injection per snapshot (MW).
    """
    project = n.links[n.links.index.str.startswith(link_prefix)]
    charging = n.links_t.p0[project.index[project.bus0 == bus]].sum(axis=1)
    discharging = -n.links_t.p1[project.index[project.bus1 == bus]].sum(axis=1)
    return discharging - charging


def calculate_peak_net_load(n: pypsa.Network, bus: str, link_prefix: str) -> float:
    """
    Calculate the peak net load (MW) at a bus.

    The net load is the load at the bus and its low voltage (prosumer) bus plus
    the charging minus the discharging of the project links. It equals the load
    in a network without project links.

    Parameters
    ----------
    n : pypsa.Network
        PyPSA network (solved).
    bus : str
        Electricity bus of the project.
    link_prefix : str
        Name prefix of the project links, "{bus} cba {project_code} ".

    Returns
    -------
    float
        Peak net load over all snapshots (MW).
    """
    buses = n.buses.index[
        (n.buses.location == bus) & n.buses.carrier.isin(["AC", "low voltage"])
    ]
    load = n.loads_t.p.loc[:, n.loads.bus.isin(buses)].sum(axis=1)
    return float((load - calculate_project_injection(n, bus, link_prefix)).max())


def calculate_max_event_energy(
    load: pd.Series, weights: pd.Series, level: float
) -> float:
    """
    Calculate the energy (MWh) of the largest load event above a level.

    An event is a run of consecutive snapshots with load above ``level``.
    Its energy is the sum of the load above ``level`` over the event.

    Parameters
    ----------
    load : pd.Series
        Load per snapshot (MW).
    weights : pd.Series
        Snapshot weightings (h).
    level : float
        Shaving level (MW).

    Returns
    -------
    float
        Energy of the largest event (MWh).
    """
    excess = (load - level).clip(lower=0) * weights
    return float(excess.groupby(excess.eq(0).cumsum()).sum().max())


def calculate_b10_indicator(
    n_reference: pypsa.Network,
    n_project: pypsa.Network,
    method: str,
    storage_project: pd.Series,
    project_code: str,
    coincident_peak_share: dict[str, float],
    grid_incremental_investment: dict[str, float],
    grid_lifetime: float,
    discount_rate: float,
    peak_hours: float,
) -> tuple[dict, dict]:
    """
    Calculate B10 indicator: transmission capacity deferral of a storage project.

    The peak load shift is the peak shaving the storage could deliver at its
    bus if it discharged in the peak hours of the load without the project.
    The load includes the low voltage (prosumer) bus at the same location.
    It is the reduction to the load level of hour ``peak_hours``, capped at
    the discharge power and lowered until the largest event above the shaving
    level fits into the usable store energy. The store is assumed full at the
    start of each event. The peak load shift is monetised with the share of
    networks whose local peak coincides with the general peak and the
    annualised incremental grid investment of the project's country. Energy
    savings are zero for storage, because round-trip losses increase
    consumption. The market peak load shift is the reduction in peak net load
    at the bus in the market dispatch, reported for transparency only.

    Parameters
    ----------
    n_reference : pypsa.Network
        Reference network.
    n_project : pypsa.Network
        Project network.
    method : str
        Either "pint" or "toot".
    storage_project : pd.Series
        Row from storage_projects.
    project_code : str
        Project code (e.g. "s1004").
    coincident_peak_share : dict[str, float]
        Share of networks where the local peak coincides with the general peak
        (p.u.) by country code, with a "default" key.
    grid_incremental_investment : dict[str, float]
        Upfront incremental grid investment per MW of peak demand (EUR/MW) by
        country code, with a "default" key.
    grid_lifetime : float
        Lifetime (years) used to annualise the grid investment.
    discount_rate : float
        Discount rate used to annualise the grid investment.
    peak_hours : float
        Maximum hours per year the storage is reserved for peak shaving.

    Returns
    -------
    tuple[dict, dict]
        Tuple of (results, units) dictionaries with B10 indicators.
    """
    bus = storage_project["bus"]
    country = bus[:2]
    link_prefix = f"{bus} cba {project_code} "
    n_with_project = n_project if method == "pint" else n_reference
    n_without_project = n_reference if method == "pint" else n_project
    if not n_with_project.links.index.str.startswith(link_prefix).any():
        raise ValueError(f"No links of project {project_code} at bus {bus}.")
    market_peak_load_shift = difference_by_method(
        calculate_peak_net_load(n_reference, bus, link_prefix),
        calculate_peak_net_load(n_project, bus, link_prefix),
        method,
    )

    storage = get_storage_attrs(storage_project, discount_rate)
    discharge_power = storage["p_nom_discharge"] * storage["efficiency_discharge"]
    usable_energy = storage["e_nom"] * storage["efficiency_discharge"]
    weights = n_without_project.snapshot_weightings.generators
    buses = n_without_project.buses.index[
        (n_without_project.buses.location == bus)
        & n_without_project.buses.carrier.isin(["AC", "low voltage"])
    ]
    load = n_without_project.loads_t.p.loc[
        :, n_without_project.loads.bus.isin(buses)
    ].sum(axis=1)
    peak = float(load.max())
    hour_n_load = float(load[get_peak_hours(load, weights, peak_hours)].min())
    lower = peak - min(discharge_power, peak - hour_n_load)
    upper = peak
    if calculate_max_event_energy(load, weights, lower) > usable_energy:
        for _ in range(50):
            level = (lower + upper) / 2
            if calculate_max_event_energy(load, weights, level) > usable_energy:
                lower = level
            else:
                upper = level
        lower = upper
    peak_load_shift = peak - lower

    share = coincident_peak_share.get(country, coincident_peak_share["default"])
    investment = grid_incremental_investment.get(
        country, grid_incremental_investment["default"]
    )
    grid_cost = calculate_annuity(grid_lifetime, discount_rate) * investment
    deferral = peak_load_shift * share * grid_cost / 1e6

    results = {
        "B10_peak_load_shift": peak_load_shift,
        "B10_market_peak_load_shift": market_peak_load_shift,
        "B10_energy_savings": 0.0,
        "coincident_peak_share": share,
        "grid_incremental_investment": investment,
        "grid_incremental_cost": grid_cost,
        "B10_transmission_capacity_deferral": deferral,
    }
    units = {
        "B10_peak_load_shift": "MW",
        "B10_market_peak_load_shift": "MW",
        "B10_energy_savings": "MW",
        "coincident_peak_share": "p.u.",
        "grid_incremental_investment": "EUR/MW",
        "grid_incremental_cost": "EUR/MW/year",
        "B10_transmission_capacity_deferral": "Meuro/year",
    }
    return results, units


def apply_indicator_units(df: pd.DataFrame) -> pd.DataFrame:
    """
    Apply units to indicators based on INDICATOR_UNITS mapping.

    Parameters
    ----------
    df : pandas.DataFrame
        DataFrame containing an 'indicator' column and optionally a 'units' column.

    Returns
    -------
    pandas.DataFrame
        DataFrame with 'units' column filled in based on INDICATOR_UNITS mapping for
        indicators that were missing units.
    """
    df = df.copy()
    missing_units = df["units"].isna() | (df["units"] == "")
    df.loc[missing_units, "units"] = df.loc[missing_units, "indicator"].map(
        INDICATOR_UNITS
    )
    unresolved = (
        df.loc[df["units"].isna() | (df["units"] == ""), "indicator"]
        .dropna()
        .unique()
        .tolist()
    )
    if unresolved:
        logger.warning("Skipping units for unmapped indicators: %s", sorted(unresolved))
    extra = set(INDICATOR_UNITS) - set(df["indicator"])
    if extra:
        logger.warning("Unused indicator units defined: %s", sorted(extra))
    return df


def build_long_indicators(indicators: dict, units: dict) -> pd.DataFrame:
    """
    Create long-format DataFrame of indicators

    Parameters
    ----------
    indicators : dict
        Dictionary of indicator values, where keys are indicator names (sometimes with suffixes like _min, _mean, _max)
        and values are the corresponding indicator values.
    units : dict
        Dictionary mapping indicator names (without suffixes) to their units. This is used to assign
        units to indicators, even if the indicator keys in the indicators dict have suffixes.

    Returns
    -------
    pandas.DataFrame
        A long-format DataFrame with columns for meta information (planning horizon, project id, etc.) and
        columns for indicator, subindex (e.g. min/mean/max), units, and value.
    """
    meta = {
        "planning_horizon": indicators.get("planning_horizon"),
        "project_id": indicators.get("project_id"),
        "project_code": indicators.get("project_code"),
        "project_type": indicators.get("project_type"),
        "method": indicators.get("cba_method"),
        "is_beneficial": indicators.get("is_beneficial"),
        "interpretation": indicators.get("interpretation"),
        "source": indicators.get("source", "Open-TYNDP"),
    }

    rows = []
    skip_keys = set(meta.keys()) | {"cba_method"}
    for key, value in indicators.items():
        if key in skip_keys:
            continue

        indicator = key
        subindex = ""
        for suffix in ["_min", "_mean", "_max", "_low", "_central", "_high"]:
            if indicator.endswith(suffix):
                indicator = indicator[: -len(suffix)]
                subindex = suffix.lstrip("_")
                break

        unit = units.get(key, "")
        if not unit:
            unit = units.get(indicator, "")

        rows.append(
            {
                **meta,
                "indicator": indicator,
                "subindex": subindex,
                "units": unit,
                "value": value,
            }
        )

    return pd.DataFrame(rows)


def load_benchmark_rows(
    benchmark_path: str | Path,
    project_id: int,
    planning_horizon: int,
    scenario: str | None,
    project_type: str | None,
) -> pd.DataFrame:
    """
    Load benchmark rows for a given project and planning horizon from the ENTSOE TYNDP 2024 results.

    This function looks through the TYNDP 2024 results CSV file for rows matching the specified project ID,
    planning horizon, scenario, and project type.

    The function applies some transformations to align the benchmark data with the calculated indicators,
    such as adjusting the planning horizon to 2040 if benchmarks are only available for 2030 and 2040,
    and mapping any "indicator_mapped" values to the "indicator" column.

    Parameters
    ----------
    benchmark_path : str or Path
        Path to the ENTSOE TYNDP 2024 results CSV file.
    project_id : int
        ID of the project for which to load benchmarks.
    planning_horizon : int
        Planning horizon for which to load benchmarks.
    scenario : str or None
        Scenario for which to load benchmarks.
    project_type : str or None
        Type of the project for which to load benchmarks.

    Returns
    -------
    pandas.DataFrame
        A DataFrame containing the benchmark rows for the specified project and planning horizon.
    """
    benchmark_horizon = planning_horizon
    if benchmark_horizon not in [2030, 2040]:
        logger.warning(
            "Benchmark data only available for 2030/2040. Using 2040 benchmarks for planning horizon %s.",
            planning_horizon,
        )
        benchmark_horizon = 2040
    path = Path(benchmark_path)
    if not path.exists():
        logger.warning("Benchmark file %s not found, skipping", path)
        return pd.DataFrame()

    benchmark = pd.read_csv(path)
    if benchmark.empty:
        return pd.DataFrame()

    if scenario and not str(scenario)[:4].isdigit():
        scenario = f"{benchmark_horizon}{scenario}"

    benchmark = benchmark.loc[
        (benchmark["project_id"] == project_id)
        & (benchmark["planning_horizon"] == benchmark_horizon)
        & (benchmark["project_type"] == project_type)
        & (benchmark["scenario"] == scenario)
    ].copy()

    if benchmark.empty:
        logger.warning(
            "No benchmark rows found for project %s (horizon %s, scenario %s, type %s)",
            project_id,
            planning_horizon,
            scenario,
            project_type,
        )
        return pd.DataFrame()

    benchmark["planning_horizon"] = planning_horizon
    if "indicator_mapped" in benchmark.columns:
        benchmark["indicator"] = benchmark["indicator_mapped"].fillna(
            benchmark["indicator"]
        )

    benchmark["method"] = (
        benchmark.get("method", None).astype(str).str.upper()
        if "method" in benchmark.columns
        else None
    )
    benchmark["source"] = "TYNDP 2024"
    benchmark["is_beneficial"] = None
    benchmark["interpretation"] = None

    return benchmark[
        [
            "planning_horizon",
            "project_id",
            "project_code",
            "project_type",
            "method",
            "is_beneficial",
            "interpretation",
            "indicator",
            "subindex",
            "units",
            "value",
            "source",
        ]
    ]


if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake(
            "make_indicators",
            run="NT/2030/ws003",
            cba_project="t4",
            horizon="2030",
            configfiles=["config/config.tyndp.yaml"],
        )
    configure_logging(snakemake)
    set_scenario_config(snakemake)

    # Load both networks
    n_reference = pypsa.Network(snakemake.input.reference)
    n_project = pypsa.Network(snakemake.input.project)

    # Validate networks are solved
    if not n_reference.is_solved:
        raise ValueError("Reference network is not solved")
    if not n_project.is_solved:
        raise ValueError("Project network is not solved")

    planning_horizon = int(snakemake.wildcards.horizon)
    # Detect method from assignments (toot or pint)
    cba_project = snakemake.wildcards.cba_project
    project_id = int(cba_project[1:])
    project_type = "storage" if cba_project.startswith("s") else "transmission"
    method = load_method(
        snakemake.input.methods, project_id, project_type, planning_horizon
    )

    # Calculate indicators
    indicators = {}
    units = {}

    noisy_costs_option = snakemake.params.remove_noisy_costs
    b1_indicators, b1_units = calculate_b1_indicator(
        n_reference,
        n_project,
        method=method,
        remove_noisy_costs=noisy_costs_option,
    )
    indicators.update(b1_indicators)
    units.update(b1_units)

    co2_societal_costs = get(snakemake.params.co2_societal_cost, planning_horizon)

    co2_ets_price = get_co2_ets_price(n_reference)
    ac_assets_reference = get_ac_electricity_producing_assets(n_reference)
    ac_assets_project = get_ac_electricity_producing_assets(n_project)

    b2_indicators, b2_units = calculate_b2_indicator(
        n_reference,
        n_project,
        method=method,
        co2_societal_costs=co2_societal_costs,
        co2_ets_price=co2_ets_price,
        ac_assets_reference=ac_assets_reference,
        ac_assets_project=ac_assets_project,
    )
    indicators.update(b2_indicators)
    units.update(b2_units)

    res_carriers = snakemake.params.tyndp_renewable_carriers
    b3_indicators, b3_units = calculate_b3_indicator(
        n_reference,
        n_project,
        method=method,
        res_carriers=res_carriers,
    )
    indicators.update(b3_indicators)
    units.update(b3_units)

    emission_factors = load_non_co2_emission_factors(snakemake.input.non_co2_emissions)
    conventional_carriers = snakemake.params.tyndp_conventional_carriers
    b4_indicators, b4_units = calculate_b4_indicator(
        n_reference,
        n_project,
        method=method,
        emission_factors=emission_factors,
        conventional_carriers=conventional_carriers,
        ac_assets_reference=ac_assets_reference,
        ac_assets_project=ac_assets_project,
    )
    indicators.update(b4_indicators)
    units.update(b4_units)

    if project_type == "storage":
        if n_project.snapshot_weightings.generators.max() > 1:
            logger.warning(
                "B9 and B10 peaks are computed from snapshots longer than 1 h, so "
                "they are snapshot means and not hourly peaks."
            )
        storage_project = pd.read_csv(
            snakemake.input.storage_projects,
            index_col=["project_id", "planning_horizon"],
        ).loc[(project_id, planning_horizon)]
        peaker_cost = snakemake.params.peaker_annualised_cost
        if peaker_cost is None:
            costs = pd.read_csv(snakemake.input.costs, index_col=0)
            peaker_cost = calculate_peaker_annualised_cost(
                costs, snakemake.params.peaker_technology
            )
        b9_indicators, b9_units = calculate_b9_indicator(
            n_reference,
            n_project,
            method=method,
            storage_project=storage_project,
            project_code=cba_project,
            res_carriers=res_carriers,
            capacity_credit=snakemake.params.capacity_credit,
            peaker_cost=peaker_cost,
            peak_hours=snakemake.params.peak_hours,
        )
        indicators.update(b9_indicators)
        units.update(b9_units)

        b10_indicators, b10_units = calculate_b10_indicator(
            n_reference,
            n_project,
            method=method,
            storage_project=storage_project,
            project_code=cba_project,
            coincident_peak_share=snakemake.params.coincident_peak_share,
            grid_incremental_investment=snakemake.params.grid_incremental_investment,
            grid_lifetime=snakemake.params.grid_lifetime,
            discount_rate=snakemake.params.discount_rate,
            peak_hours=snakemake.params.peak_hours,
        )
        indicators.update(b10_indicators)
        units.update(b10_units)

    # Add project metadata
    indicators["planning_horizon"] = planning_horizon
    indicators["project_id"] = project_id  # numeric id
    indicators["project_code"] = cba_project
    indicators["project_type"] = project_type
    indicators["cba_method"] = method.upper()
    logger.info(
        f"Project {indicators['project_id']} is {'beneficial' if indicators['is_beneficial'] else 'not beneficial'} for {indicators['cba_method']}. B1 indicator: {indicators['B1_total_system_cost_change']:.2f} Meuro/year"
    )

    # Convert to DataFrame and save
    df_model = build_long_indicators(indicators, units)

    benchmark_rows = load_benchmark_rows(
        snakemake.input.benchmark,
        indicators["project_id"],
        planning_horizon,
        snakemake.params.tyndp_scenario,
        project_type,
    )

    if not benchmark_rows.empty:
        benchmark_rows = benchmark_rows.reindex(
            columns=df_model.columns, fill_value=None
        )
        df = pd.concat([df_model, benchmark_rows], ignore_index=True)
    else:
        df = df_model

    df = apply_indicator_units(df)

    df["wscenario"] = f"ws{snakemake.params.wscenario:03d}"

    # Get version
    version = get_version()
    df["version"] = version

    df.to_csv(snakemake.output.indicators, index=False)
