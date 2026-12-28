# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT

"""
Electricity configuration.

See docs in https://open-tyndp.readthedocs.io/en/latest/configuration/#electricity_cf
"""

from typing import Literal

from pydantic import (
    BaseModel,
    ConfigDict,
    Field,
    PositiveFloat,
    field_validator,
    model_validator,
)

from scripts.lib.validation.config._base import ConfigModel


class _OperationalReserveConfig(ConfigModel):
    """Configuration for `electricity.operational_reserve` settings."""

    activate: bool = Field(
        False,
        description="Whether to take operational reserve requirements into account during optimisation.",
    )
    epsilon_load: float = Field(
        0.02,
        description="share of total load.",
    )
    epsilon_vres: float = Field(
        0.02,
        description="share of total renewable supply.",
    )
    contingency: float = Field(
        4000,
        description="Fixed reserve capacity (MW).",
    )


class _MaxHoursConfig(BaseModel):
    """Configuration for `electricity.max_hours` settings."""

    battery: float = Field(
        6,
        description="Maximum state of charge capacity of the battery in terms of hours at full output capacity `p_nom`. Cf. `PyPSA documentation <https://docs.pypsa.org/latest/user-guide/components/storage-units/>`_.",
    )
    li_ion: float = Field(
        6,
        description="Maximum state of charge capacity of the lithium-ion storage in terms of hours at full output capacity `p_nom`. Cf. `PyPSA documentation <https://docs.pypsa.org/latest/user-guide/components/storage-units/>`_.",
        alias="li-ion",
    )
    lfp: float = Field(
        6,
        description="Maximum state of charge capacity of the lithium-ion-LFP storage in terms of hours at full output capacity `p_nom`. Cf. `PyPSA documentation <https://docs.pypsa.org/latest/user-guide/components/storage-units/>`_.",
    )
    vanadium: float = Field(
        10,
        description="Maximum state of charge capacity of the vanadium-redox-flow storage in terms of hours at full output capacity `p_nom`. Cf. `PyPSA documentation <https://docs.pypsa.org/latest/user-guide/components/storage-units/>`_.",
    )
    lair: float = Field(
        12,
        description="Maximum state of charge capacity of the liquid-air storage in terms of hours at full output capacity `p_nom`. Cf. `PyPSA documentation <https://docs.pypsa.org/latest/user-guide/components/storage-units/>`_.",
    )
    pair: float = Field(
        24,
        description="Maximum state of charge capacity of the compressed-air-adiabatic storage in terms of hours at full output capacity `p_nom`. Cf. `PyPSA documentation <https://docs.pypsa.org/latest/user-guide/components/storage-units/>`_.",
    )
    iron_air: float = Field(
        100,
        description="Hours the iron-air storage sustains its full output capacity `p_nom`, i.e. hours of dispatched energy, rather than the state of charge in hours taken by the other storage technologies (cf. `PyPSA documentation <https://docs.pypsa.org/latest/user-guide/components/storage-units/>`_). The store is sized by dividing by the discharge efficiency, matching how duration and cost per kWh are quoted for iron-air.",
        alias="iron-air",
    )
    H2: float = Field(
        168,
        description="Maximum state of charge capacity of the hydrogen storage in terms of hours at full output capacity `p_nom`. Cf. `PyPSA documentation <https://docs.pypsa.org/latest/user-guide/components/storage-units/>`_.",
    )


class _ExtendableCarriersConfig(BaseModel):
    """Configuration for `electricity.extendable_carriers` settings."""

    Generator: list[str] = Field(
        default_factory=lambda: [
            "solar",
            "solar-hsat",
            "onwind",
            "offwind-ac",
            "offwind-dc",
            "offwind-float",
            "OCGT",
            "CCGT",
        ],
        description="Defines existing or non-existing conventional and renewable power plants to be extendable during the optimization. Conventional generators can only be built/expanded where already existent today. If a listed conventional carrier is not included in the `conventional_carriers` list, the lower limit of the capacity expansion is set to 0.",
    )
    StorageUnit: list[str] = Field(
        default_factory=list,
        description="Adds extendable storage units at every node/bus after clustering without capacity limits and with zero initial capacity. Supported technologies include battery, H2, li-ion, vanadium, lfp, lair, pair, and iron-air.",
    )
    Store: list[str] = Field(
        default_factory=lambda: ["battery", "H2"],
        description="Adds extendable storage units at every node/bus after clustering without capacity limits and with zero initial capacity. Supported technologies include battery, H2, li-ion, vanadium, lfp, lair, pair, and iron-air.",
    )
    Link: list[str] = Field(
        default_factory=list,
        description="Adds extendable links (H2 pipelines only) at every connection where there are lines or HVDC links without capacity limits and with zero initial capacity. Hydrogen pipelines require hydrogen storage to be modelled as `Store`.",
    )


class _TechnologyMappingConfig(BaseModel):
    """Configuration for `electricity.estimate_renewable_capacities.technology_mapping` settings."""

    Offshore: str = Field(
        "offwind-ac",
        description="PyPSA-Eur carrier that is considered for existing offshore wind technology (IRENA, GEM).",
    )
    Onshore: str = Field(
        "onwind",
        description="PyPSA-Eur carrier that is considered for existing onshore wind capacities (IRENA, GEM).",
    )
    PV: str = Field(
        "solar",
        description="PyPSA-Eur carrier that is considered for existing solar PV capacities (IRENA, GEM).",
    )


class _EstimateRenewableCapacitiesConfig(BaseModel):
    """Configuration for `electricity.estimate_renewable_capacities` settings."""

    enable: bool = Field(
        True,
        description="Activate routine to estimate renewable capacities in rule `add_electricity`. This option should not be used in combination with pathway planning `foresight: myopic` or `foresight: perfect` as renewable capacities are added differently in `add_existing_baseyear`.",
    )
    from_powerplantmatching: bool = Field(
        True,
        description="Add renewable capacities from powerplantmatching dataset.",
    )
    from_irenastat: bool = Field(
        False,
        description="Supplement powerplantmatching dataset with heuristics based on country-level renewable capacities from IRENA (IRENASTAT).",
    )
    year: int = Field(
        2024,
        description="Renewable capacities are based on existing capacities reported by IRENA (IRENASTAT) for the specified year.",
    )
    expansion_limit: float | bool = Field(
        False,
        description="Artificially limit maximum IRENA capacities to a factor. For example, an `expansion_limit: 1.1` means 110% of capacities. If false are chosen, the estimated renewable potentials determine by the workflow are used.",
    )
    technology_mapping: _TechnologyMappingConfig = Field(
        default_factory=_TechnologyMappingConfig,
        description="Mapping between PyPSA-Eur and powerplantmatching technology names.",
    )


class _AutarkyConfig(BaseModel):
    """Configuration for `electricity.autarky` settings."""

    enable: bool = Field(
        False,
        description="Require each node to be autarkic by removing all lines and links.",
    )
    by_country: bool = Field(
        False,
        description="Require each country to be autarkic by removing all cross-border lines and links. `electricity: autarky` must be enabled.",
    )


class _PecdPreBuiltConfig(BaseModel):
    """Configuration for `electricity.pecd_renewable_profiles.pre_built` settings."""

    wscenarios: list[int] = Field(
        default_factory=lambda: [3, 21, 29, 32, 37, 59, 65, 71, 77, 91, 92, 106],
        description="List of weather scenarios to filter for when creating the PECD pre-built. The scenario numbering ranges between 1-120.",
    )

    @field_validator("wscenarios")
    @classmethod
    def validate_wscenarios(cls, v: list[int]) -> list[int]:
        """Validate that weather scenarios are between 1 and 120."""
        for year in v:
            if not 1 <= year <= 120:
                raise ValueError(f"Weather scenario {year} must be between 1 and 120")
        return v


class _PecdRenewableProfilesConfig(BaseModel):
    """Configuration for `electricity.pecd_renewable_profiles` settings."""

    enable: bool = Field(
        False,
        description="Activate PECD renewable profiles from TYNDP 2026 instead of default renewable profiles for specified renewable technologies below.",
    )
    pre_built: _PecdPreBuiltConfig = Field(
        default_factory=_PecdPreBuiltConfig,
        description="A new pre-built version is prepared when the configured PECD version (`tyndp_pecd`) is not already set to a pre-built version.",
    )
    fill_gaps_method: str = Field(
        "zero",
        description="The chosen method for filling gaps in the PECD data to the modelled nodes. Can be either `zero` to fill with zero values or any other aggregation method such as `mean`, `median`, `max` or similar.",
    )
    available_years: list[int] = Field(
        default_factory=lambda: [2030, 2035, 2040, 2050],
        description="List of years for which PECD data is available.",
    )
    technologies: list[
        Literal[
            "Wind_Offshore",
            "Solar PV Rooftop",
            "Solar PV Utility",
            "Wind_Onshore",
            "CSP_noStorage_0h_dispatched",
        ]
    ] = Field(
        default_factory=lambda: [
            "Wind_Offshore",
            "Solar PV Rooftop",
            "Solar PV Utility",
            "Wind_Onshore",
            "CSP_noStorage_0h_dispatched",
        ],
        description="The PECD technologies whose PECD profile is used. These PECD technologies and their profiles are mapped to `tyndp_renewable_carriers`. Please make sure that the mapping is included in the `tyndp_technology_map.csv` file.",
    )


class _HydroEnergyPenaltiesConfig(BaseModel):
    """Configuration for `electricity.pecd_hydro_profiles.penalties` settings."""

    min_turb_en: PositiveFloat = Field(
        1000.0,
        description="Penalty in EUR/MWh for falling below the TYNDP weekly minimum turbine energy.",
    )
    max_turb_en: PositiveFloat = Field(
        1000.0,
        description="Penalty in EUR/MWh for exceeding the TYNDP weekly maximum turbine energy.",
    )


class _PecdHydroProfilesConfig(BaseModel):
    """Configuration for `electricity.pecd_hydro_profiles` settings."""

    enable: bool = Field(
        False,
        description="Activate PECD v4.2 hydro inflow profiles from TYNDP 2026 instead of default hydro profiles.",
    )
    constraints: bool = Field(
        False,
        description="Apply TYNDP 2026 hydro constraints (turbine power limits, reservoir level bounds and weekly turbine energy limits). Requires `enable`.",
    )
    penalties: _HydroEnergyPenaltiesConfig = Field(
        default_factory=_HydroEnergyPenaltiesConfig,
        description="Penalties in EUR/MWh for deviating from the TYNDP weekly turbine energy limits, which are soft constraints as dry weather years can make them infeasible.",
    )
    available_years: list[int] = Field(
        default_factory=lambda: [2030, 2035, 2040, 2050],
        description="List of years for which PECD hydro inflows data is available.",
    )
    technologies: list[Literal["HRR", "HPI", "HRI", "HOL", "HCL"]] = Field(
        default_factory=lambda: ["HRR", "HPI", "HRI", "HOL", "HCL"],
        description="The hydro technologies for which PECD hydro inflows data is used, as PECD codes: HRR (run of river), HPI (pondage), HRI (reservoir), HOL (open-loop pumped storage), HCL (closed-loop pumped storage).",
    )

    @model_validator(mode="after")
    def check_constraints_require_enable(self):
        if self.constraints and not self.enable:
            raise ValueError(
                "'electricity:pecd_hydro_profiles:constraints' requires "
                "'electricity:pecd_hydro_profiles:enable'."
            )
        return self


class _PemmdbCapacitiesConfig(BaseModel):
    """Configuration for `electricity.pemmdb_capacities` settings."""

    enable: bool = Field(
        False,
        description="Activate PEMMDB capacities, must-runs and availabilities from TYNDP 2026.",
    )
    nprocesses: int = Field(
        4,
        description="Number of parallel processes when reading pemmdb data.",
    )
    available_years: list[int] = Field(
        default_factory=lambda: [2030, 2035, 2040, 2050],
        description="List of years for which PEMMDB data is available.",
    )
    technologies: list[
        Literal[
            "Solar",
            "Wind",
            "Hydro",
            "Other_RES",
            "Gas",
            "Nuclear",
            "Hard_coal",
            "Lignite",
            "Light_oil",
            "Heavy_oil",
            "Oil_shale",
            "Other_Non-RES",
            "Hydrogen",
            "Electrolyser",
            "Battery",
            "DSR",
        ]
    ] = Field(
        default_factory=lambda: [
            "Solar",
            "Wind",
            "Hydro",
            "Other_RES",
            "Gas",
            "Nuclear",
            "Hard_coal",
            "Lignite",
            "Light_oil",
            "Heavy_oil",
            "Oil_shale",
            "Other_Non-RES",
            "Hydrogen",
            "Electrolyser",
            "Battery",
            "DSR",
        ],
        description="The PEMMDB technologies which are available and which data shall be used.",
    )


class ElectricityConfig(BaseModel):
    """Configuration for `electricity` settings."""

    voltages: list[float] = Field(
        default_factory=lambda: [220.0, 300.0, 330.0, 380.0, 400.0, 500.0, 750.0],
        description="Voltage levels to consider.",
    )
    base_network: Literal["entsoegridkit", "osm", "tyndp"] = Field(
        "osm",
        description="Specify the underlying base network, i.e. GridKit (based on ENTSO-E web map extract), OpenStreetMap (OSM), or TYNDP.",
    )
    remove_unconnected_components: bool = Field(
        True,
        description="If `true`, buses not connected to the main grid are removed in `base_network`; if `false`, they are kept and only isolated AC buses without load, generation or storage are removed in `compose_network`.",
    )
    tyndp_reference_year: int = Field(
        2030,
        description="Planning-horizon year of the TYNDP reference grid used to build the static base network topology and its initial NTC, when `base_network` is 'tyndp'. The node/link topology is identical across all TYNDP planning horizons, only NTC differs, so a single fixed year is used here; per-horizon NTC for `tyndp_scenario` runs is instead applied later, in `prepare_sector_network`.",
    )
    gaslimit_enable: bool = Field(
        False,
        description="Add an overall absolute gas limit configured in `electricity: gaslimit`.",
    )
    gaslimit: float | bool = Field(
        False,
        description="Global gas usage limit.",
    )
    operational_reserve: _OperationalReserveConfig = Field(
        default_factory=_OperationalReserveConfig,
        description="Settings for reserve requirements following `GenX <https://genxproject.github.io/GenX.jl/stable/Model_Reference/core/>`_.",
    )
    max_hours: _MaxHoursConfig = Field(
        default_factory=_MaxHoursConfig,
        description="Maximum storage hours configuration.",
    )
    extendable_carriers: _ExtendableCarriersConfig = Field(
        default_factory=_ExtendableCarriersConfig,
        description="Defines which carriers are extendable during optimization.",
    )
    powerplants_filter: str | bool = Field(
        "(DateOut > 2025 or DateOut != DateOut) and (DateIn < 2026 or DateIn != DateIn)",
        description="Filter query for the default powerplant database.",
    )
    custom_powerplants: str | bool = Field(
        False,
        description="Filter query for the custom powerplant database.",
    )
    everywhere_powerplants: list[str] = Field(
        default_factory=list,
        description="List of conventional power plants to add to every node in the model with zero initial capacity. To be used in combination with `extendable_carriers` to allow for building conventional powerplants irrespective of existing locations.",
    )
    conventional_carriers: list[str] = Field(
        default_factory=lambda: [
            "nuclear",
            "oil",
            "OCGT",
            "CCGT",
            "coal",
            "lignite",
            "geothermal",
            "waste",
            "biomass",
        ],
        description="List of conventional power plants to include in the model from `resources/powerplants.csv`. If an included carrier is also listed in `extendable_carriers`, the capacity is taken as a lower bound.",
    )
    tyndp_conventional_carriers: list[
        Literal[
            "gas",
            "coal",
            "lignite",
            "uranium",
            "oil-light",
            "oil-heavy",
            "oil-shale",
        ]
    ] = Field(
        default_factory=list,
        description="List of TYNDP conventional power plants to include in the model.",
    )
    group_tyndp_conventionals: bool = Field(
        True,
        description="Whether to group together different TYNDP conventional technologies according to a predetermined mapping specified in `data/tyndp_technology_map.csv`.",
    )
    renewable_carriers: list[str] = Field(
        default_factory=lambda: [
            "solar",
            "solar-hsat",
            "onwind",
            "offwind-ac",
            "offwind-dc",
            "offwind-float",
            "hydro",
        ],
        description="List of renewable generators to include in the model.",
    )
    tyndp_renewable_carriers: list[
        Literal[
            "solar-pv",
            "solar-pv-utility",
            "solar-pv-rooftop",
            "solar-pv-utility-sres",
            "solar-pv-utility-dres",
            "onwind",
            "onwind-sres",
            "onwind-dres",
            "offwind-r",
            "offwind-oh",
            "offwind-dres-r",
            "offwind-dres-oh",
            "offwind-sres-r",
            "offwind-sres-oh",
            "other-res",
            "hydro-ror",
            "hydro-reservoir",
            "hydro-pondage",
            "hydro-phs",
            "hydro-phs-pure",
        ]
    ] = Field(
        default_factory=list,
        description="List of TYNDP renewable generators to include in the model. Technologies covered by specified TYNDP renewable carriers need to be removed from `estimate_renewable_carriers` technology list.",
    )
    tyndp_stores: list[
        Literal["battery", "H2 cavern-storage", "H2 tank-storage", "home battery"]
    ] = Field(
        default_factory=list,
        description="List of TYNDP storage units (battery and/or hydrogen).",
    )
    pecd_renewable_profiles: _PecdRenewableProfilesConfig = Field(
        default_factory=_PecdRenewableProfilesConfig,
        description="PECD (Pan-European Climate Database) renewable profiles configuration.",
    )
    pecd_hydro_profiles: _PecdHydroProfilesConfig = Field(
        default_factory=_PecdHydroProfilesConfig,
        description="PECD hydro inflow profiles configuration.",
    )
    pemmdb_capacities: _PemmdbCapacitiesConfig = Field(
        default_factory=_PemmdbCapacitiesConfig,
        description="PEMMDB capacities configuration.",
    )
    estimate_renewable_capacities: _EstimateRenewableCapacitiesConfig = Field(
        default_factory=_EstimateRenewableCapacitiesConfig,
        description="Configuration for estimating renewable capacities.",
    )
    estimate_battery_capacities: bool = Field(
        False,
        description="Enable estimation of existing battery storage capacities.",
    )
    autarky: _AutarkyConfig = Field(
        default_factory=_AutarkyConfig,
        description="Autarky configuration.",
    )
    transmission_limit: str | dict[int, str] = Field(
        "vopt",
        description="Limit on transmission expansion. The first part can be `v` (for setting a limit on line volume) or `c` (for setting a limit on line cost). The second part can be `opt` or a float bigger than one (e.g. 1.25). If `opt` is chosen line expansion is optimised according to its capital cost (where the choice `v` only considers overhead costs for HVDC transmission lines, while `c` uses more accurate costs distinguishing between overhead and underwater sections and including inverter pairs). The setting `v1.25` will limit the total volume of line expansion to 25% of currently installed capacities weighted by individual line lengths. The setting `c1.25` will allow to build a transmission network that costs no more than 25 % more than the current system. Can be given per planning horizon, e.g. `{2030: v1.05, 2040: v1.1}`. With myopic foresight, the limit of each subsequent planning horizon is relative to the transmission capacities of the previous planning horizon. Per-horizon values are not supported for perfect foresight.",
    )
    constrain_dsr: bool = Field(
        True,
        description="Toggles specific dispatch constraints for DSR units within the SB workflow.",
    )
    model_config = ConfigDict(populate_by_name=True)

    @model_validator(mode="after")
    def check_tyndp_batteries_not_extendable(self) -> "ElectricityConfig":
        """Validate that TYNDP batteries are not also listed as extendable stores."""
        overlap = (
            {"battery", "home battery"}
            & set(self.tyndp_stores)
            & set(self.extendable_carriers.Store)
        )
        if overlap:
            raise ValueError(
                f"{sorted(overlap)} must not be listed in both "
                "'electricity:tyndp_stores' and 'electricity:extendable_carriers:Store'. "
                "TYNDP batteries are added with fixed PEMMDB capacities."
            )
        return self
