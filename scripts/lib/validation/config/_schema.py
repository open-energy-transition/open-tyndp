# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT


import math
from typing import Literal

import pandas as pd
from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

from scripts.lib.validation.config._base import ConfigModel
from scripts.lib.validation.config.adjustments import AdjustmentsConfig
from scripts.lib.validation.config.atlite import AtliteConfig
from scripts.lib.validation.config.biomass import BiomassConfig
from scripts.lib.validation.config.cba import CbaConfig
from scripts.lib.validation.config.clustering import ClusteringConfig
from scripts.lib.validation.config.co2_budget import Co2BudgetConfig
from scripts.lib.validation.config.conventional import ConventionalConfig
from scripts.lib.validation.config.costs import CostsConfig
from scripts.lib.validation.config.countries import CountriesConfig
from scripts.lib.validation.config.data import DataConfig
from scripts.lib.validation.config.electricity import ElectricityConfig
from scripts.lib.validation.config.enable import EnableConfig
from scripts.lib.validation.config.energy import EnergyConfig
from scripts.lib.validation.config.existing_capacities import ExistingCapacitiesConfig
from scripts.lib.validation.config.foresight import ForesightConfig
from scripts.lib.validation.config.industry import IndustryConfig
from scripts.lib.validation.config.lines import LinesConfig
from scripts.lib.validation.config.links import LinksConfig
from scripts.lib.validation.config.load import LoadConfig
from scripts.lib.validation.config.overpass_api import OverpassApiConfig
from scripts.lib.validation.config.plotting import PlottingConfig
from scripts.lib.validation.config.pypsa_eur import PypsaEurConfig
from scripts.lib.validation.config.renewable import RenewableConfig
from scripts.lib.validation.config.run import RunConfig
from scripts.lib.validation.config.sector import SectorConfig
from scripts.lib.validation.config.snapshots import SnapshotsConfig
from scripts.lib.validation.config.solar_thermal import SolarThermalConfig
from scripts.lib.validation.config.solving import SolvingConfig
from scripts.lib.validation.config.transformers import TransformersConfig
from scripts.lib.validation.config.transmission_projects import (
    TransmissionProjectsConfig,
)


class LoggingConfig(ConfigModel):
    """Configuration for top level `logging` settings."""

    level: Literal["DEBUG", "INFO", "WARNING", "ERROR", "CRITICAL"] = Field(
        "INFO",
        description="Restrict console outputs to all infos, warning or errors only",
    )
    format: str = Field(
        "%(levelname)s:%(name)s:%(message)s",
        description="Custom format for log messages. See `LogRecord <https://docs.python.org/3/library/logging.html#logging.LogRecord>`_ attributes.",
    )


class RemoteConfig(ConfigModel):
    """Configuration for top level `remote` settings."""

    ssh: str = Field(
        "",
        description="Optionally specify the SSH of a remote cluster to be synchronized.",
    )
    path: str = Field(
        "",
        description="Optionally specify the file path within the remote cluster to be synchronized.",
    )
    sync_file: dict[str, list[str]] = Field(
        default_factory=dict,
        description="Files to pull from the remote cluster with the `sync_file` and `sync_file_dry` rules, keyed by top-level directory (`results`, `resources` or `logs`). Each value is a list of rsync include patterns relative to `<dir>/<prefix>/<run-name>/`. Each pattern applies to every configured run name. `*` matches within one path level (e.g. `cba/networks/project_t335_*.nc`), `**` matches across levels, and `***` matches the directory and everything below it (e.g. `cba/***`). Patterns without a match are skipped silently. `sync_exclude` does not apply to these rules.",
    )
    sync_exclude: list[str] = Field(
        default_factory=list,
        description="Patterns to skip when pulling the `results` and `resources` directories with the `sync` and `sync_dry` rules. Passed to `rsync --exclude`. Use unanchored patterns (e.g. `cba/networks`), which match at any depth, or use a leading `/` to anchor the pattern relative to the transfer root (e.g. `/results/tyndp/NT/cba/networks`, assuming the prefix is `tyndp` and the run name is `NT`).",
    )


class RepresentativeWeatherScenariosTyndpConfig(ConfigModel):
    """Configuration for top level `representative_weather_scenarios_tyndp` settings."""

    weights: dict[int, dict[int, float]] = Field(
        default_factory=lambda: {
            2030: {29: 0.30, 3: 0.63, 21: 0.07},
            2035: {37: 0.43, 59: 0.33, 32: 0.24},
            2040: {77: 0.40, 71: 0.40, 65: 0.20},
            2050: {106: 0.20, 91: 0.23, 92: 0.57},
        },
        description="Representative weather scenarios of the TYNDP 2026 weather clustering and their weights, as a mapping of planning horizon to weather scenario (climate year column index, e.g. 29 for `WS029`) to weight. The weight of a weather scenario is the share of the 30 weather scenarios of its planning horizon in its cluster. The order of the weather scenarios is the cluster order. Source: [TYNDP 2026 Scenarios Methodology Report, Annex III](https://2026.entsos-tyndp-scenarios.eu/scenarios-methodology-report/annex-iii-weather-year-selection-methodology/), Table 36.",
    )
    select: Literal["all", "first"] | dict[int, list[int]] = Field(
        "first",
        description="Weather scenarios to model per planning horizon: `all` takes every weather scenario of a horizon in `weights`, `first` the first one per horizon, and a mapping such as `{2030: [3, 29]}` an explicit list per horizon. In a TYNDP config (`tyndp_scenario` set), every scenario in `run.scenarios` is split into one single-horizon run `{scenario}/{horizon}/ws{ws:03d}` per planning horizon and selected weather scenario.",
    )

    @field_validator("weights")
    @classmethod
    def check_weights_sum_to_one(
        cls, v: dict[int, dict[int, float]]
    ) -> dict[int, dict[int, float]]:
        """Check that the weights of each planning horizon add up to one."""
        wrong = {
            horizon: round(sum(weights.values()), 6)
            for horizon, weights in v.items()
            if not math.isclose(sum(weights.values()), 1, abs_tol=1e-6)
        }
        if wrong:
            raise ValueError(
                f"The weights of each planning horizon must add up to 1, "
                f"but add up to {wrong} (planning horizon: sum)."
            )
        return v

    @model_validator(mode="after")
    def check_select_in_weights(self) -> "RepresentativeWeatherScenariosTyndpConfig":
        """Check that a `select` mapping only lists weather scenarios of `weights`."""
        if isinstance(self.select, str):
            return self
        unknown = [
            (horizon, ws)
            for horizon, wss in self.select.items()
            for ws in wss
            if ws not in self.weights.get(horizon, {})
        ]
        if unknown:
            raise ValueError(
                f"Weather scenarios {unknown} (horizon, weather scenario) in `select` "
                "are not in `weights`."
            )
        return self


class ConfigSchema(BaseModel):
    """
    Combined configuration schema for PyPSA-EUR.
    """

    # TODO Change to extra='forbid' once schema covers all config options
    # For soft-forks it is recommended to either extend the schema for full config
    # coverage or allow extra fields with extra='allow'
    model_config = ConfigDict(extra="allow", title="Open-TYNDP Configuration")

    _name: str = "default"
    """internal attribute to track the config filename following the application of config updates"""
    _docs_url: str = (
        "https://open-tyndp.readthedocs.io/en/latest/configuration/#{field_name}_cf"
    )

    # Top-level fields (from TopLevelConfig)
    version: str = Field(
        "v0.10", description="Version of Open-TYNDP. Descriptive only."
    )
    tutorial: bool = Field(
        False,
        description="Switch to retrieve the tutorial data set instead of the full data set.",
    )
    data_config: str | None = Field(
        None,
        description="Switch for loading a config file 'config/data.{data_config}.yaml' for default data sources.",
    )
    logging: LoggingConfig = Field(
        default_factory=LoggingConfig,
        description="Logging configuration for the workflow",
    )
    remote: RemoteConfig = Field(
        default_factory=RemoteConfig,
        description="Configuration for remote workflow execution",
    )

    run: RunConfig = Field(
        default_factory=RunConfig,
        description="Run configuration for Open-TYNDP workflow execution.",
    )
    foresight: ForesightConfig = Field(
        default_factory=ForesightConfig,
        description="Foresight mode for the optimization. See Foresight Options for detailed explanations.",
    )
    tyndp_scenario: Literal["NT", "HEV", "LEV", False] = Field(
        False,
        description="Scenario configuration of the TYNDP data, which is one of NT (National Trends +), HEV (High Economic Variant) or LEV (Low Economic Variant). False disables the TYNDP-specific rules.",
    )
    hurdle_costs: float = Field(
        0.01,
        description="Hurdle cost applied as marginal cost to transmission links (EUR/MWh), used to discourage loop flows. Applied to the electricity and hydrogen grids in Scenario Building and to the DC links in the Cost-Benefit Analysis.",
    )
    representative_weather_scenarios_tyndp: RepresentativeWeatherScenariosTyndpConfig = Field(
        default_factory=RepresentativeWeatherScenariosTyndpConfig,
        description="Representative weather scenarios of the TYNDP 2026 weather clustering modelled per planning horizon.",
    )
    launch_explorer: bool = Field(
        False,
        description="Switch to launch the PyPSA-Explorer with the result networks.",
    )
    planning_horizons: list[int] = Field(
        [2050],
        description="Planning horizon year(s) for the optimization.",
    )

    @field_validator("planning_horizons", mode="before")
    @classmethod
    def normalize_planning_horizons(cls, v):
        if isinstance(v, (int, str)):
            return [int(v)]
        return [int(h) for h in v]

    countries: CountriesConfig = Field(
        default_factory=CountriesConfig,
        description="European countries defined by their Two-letter country codes (ISO 3166-1) which should be included in the energy system model.",
    )
    snapshots: SnapshotsConfig = Field(
        default_factory=SnapshotsConfig,
        description="Configuration for the time period snapshots.",
    )
    enable: EnableConfig = Field(
        default_factory=EnableConfig,
        description="Flags to enable/disable workflow features.",
    )
    co2_budget: Co2BudgetConfig = Field(
        default_factory=Co2BudgetConfig,
        description="CO2 budget as fraction of 1990 emissions per planning horizon year.",
    )
    electricity: ElectricityConfig = Field(
        default_factory=ElectricityConfig,
        description="Electricity sector configuration.",
    )
    atlite: AtliteConfig = Field(
        default_factory=AtliteConfig,
        description="Atlite cutout configuration for weather data.",
    )
    renewable: RenewableConfig = Field(
        default_factory=RenewableConfig,
        description="Renewable energy technologies configuration.",
    )
    conventional: ConventionalConfig = Field(
        default_factory=ConventionalConfig,
        description="Conventional power plants configuration.",
    )
    lines: LinesConfig = Field(
        default_factory=LinesConfig,
        description="Transmission lines configuration.",
    )
    links: LinksConfig = Field(
        default_factory=LinksConfig,
        description="HVDC links configuration.",
    )
    transmission_projects: TransmissionProjectsConfig = Field(
        default_factory=TransmissionProjectsConfig,
        description="Transmission projects configuration.",
    )
    transformers: TransformersConfig = Field(
        default_factory=TransformersConfig,
        description="Transformers configuration.",
    )
    load: LoadConfig = Field(
        default_factory=LoadConfig,
        description="Electrical load configuration.",
    )
    pypsa_eur: PypsaEurConfig = Field(
        default_factory=PypsaEurConfig,
        description="PyPSA-Eur component filtering configuration.",
    )
    energy: EnergyConfig = Field(
        default_factory=EnergyConfig,
        description="Energy totals configuration.",
    )
    biomass: BiomassConfig = Field(
        default_factory=BiomassConfig,
        description="Biomass configuration.",
    )
    solar_thermal: SolarThermalConfig = Field(
        default_factory=SolarThermalConfig,
        description="Solar thermal configuration.",
    )
    existing_capacities: ExistingCapacitiesConfig = Field(
        default_factory=ExistingCapacitiesConfig,
        description="Existing capacities grouping configuration.",
    )
    sector: SectorConfig = Field(
        default_factory=SectorConfig,
        description="Sector coupling configuration.",
    )
    industry: IndustryConfig = Field(
        default_factory=IndustryConfig,
        description="Industry sector configuration.",
    )
    costs: CostsConfig = Field(
        default_factory=CostsConfig,
        description="Cost assumptions configuration.",
    )
    clustering: ClusteringConfig = Field(
        default_factory=ClusteringConfig,
        description="Network clustering configuration.",
    )
    adjustments: AdjustmentsConfig = Field(
        default_factory=AdjustmentsConfig,
        description="Network adjustments configuration.",
    )
    solving: SolvingConfig = Field(
        default_factory=SolvingConfig,
        description="Solver and optimization configuration.",
    )
    data: DataConfig = Field(
        default_factory=DataConfig,
        description="Data source configuration.",
    )
    overpass_api: OverpassApiConfig = Field(
        default_factory=OverpassApiConfig,
        description="Overpass API configuration for OSM data retrieval.",
    )
    cba: CbaConfig = Field(
        default_factory=CbaConfig,
        description="Cost-Benefit Analysis (CBA) configuration.",
    )
    plotting: PlottingConfig = Field(
        default_factory=PlottingConfig,
        description="Plotting and summary settings.",
    )

    @model_validator(mode="before")
    @classmethod
    def check_no_secrets_section(cls, data):
        """Prevent secrets from being stored in config."""
        if isinstance(data, dict) and "secrets" in data:
            raise ValueError(
                "The 'secrets:' section is no longer supported in config to avoid "
                "leaking credentials. Use environment variables instead (e.g., "
                "CORINE_API_TOKEN). You can set these in a .env file in the project root."
            )
        return data

    @model_validator(mode="after")
    def check_tyndp_distribution_grid_without_transmission_efficiency(self):
        if (
            self.tyndp_scenario
            and "electricity distribution grid"
            in self.sector.transmission_efficiency.enable
        ):
            raise ValueError(
                "'sector:transmission_efficiency:enable' must not contain "
                "'electricity distribution grid' for a TYNDP scenario. TYNDP "
                "transmission and distribution grid losses are already included in "
                "the electricity demand time series. The TYNDP distribution grid is "
                "also modelled as two unidirectional links carrying wheeling charges; "
                "splitting them again adds a reverse link per direction that bypasses "
                "the charge."
            )
        return self

    @model_validator(mode="after")
    def check_tyndp_requires_distribution_grid(self):
        if self.tyndp_scenario and not self.sector.electricity_distribution_grid:
            raise ValueError(
                "'sector:electricity_distribution_grid' must be enabled for a TYNDP "
                "scenario. The TYNDP prosumer nodes (`RETE`), to which prosumer "
                "electricity demand and home EV charging are attached, are only "
                "added with the electricity distribution grid."
            )
        return self

    @model_validator(mode="after")
    def check_tyndp_disables_heating(self):
        if self.tyndp_scenario and self.sector.heating:
            raise ValueError(
                "'sector:heating' must be disabled for a TYNDP scenario. TYNDP "
                "heating is represented by the hybrid heat pumps, which are added "
                "independently of 'sector:heating'."
            )
        return self

    @model_validator(mode="after")
    def check_tyndp_requires_transport(self):
        if self.tyndp_scenario and not self.sector.transport:
            raise ValueError(
                "'sector:transport' must be enabled for a TYNDP scenario. TYNDP "
                "capacities are fixed, so omitting the EV fleets and land transport "
                "demand would leave the system oversupplied."
            )
        return self

    @model_validator(mode="after")
    def check_hydro_constraints_without_perfect_foresight(self):
        if (
            self.foresight.root == "perfect"
            and self.electricity.pecd_hydro_profiles.constraints
        ):
            raise ValueError(
                "'electricity:pecd_hydro_profiles:constraints' is not supported with "
                "perfect foresight, as TYNDP weekly hydro energy limits are only "
                "defined for a single planning horizon."
            )
        return self

    @model_validator(mode="after")
    def check_hydro_constraints_temporal_resolution(self):
        if not self.electricity.pecd_hydro_profiles.constraints:
            return self
        temporal = self.clustering.temporal
        if temporal.representative or temporal.segmentation:
            raise ValueError(
                "'electricity:pecd_hydro_profiles:constraints' is not supported with "
                "'clustering:temporal:representative' or 'segmentation'. Use "
                "'averaging' with an offset that divides a week, e.g. '24h' or '168h'."
            )
        if temporal.averaging and pd.Timedelta(weeks=1) % pd.Timedelta(
            temporal.averaging
        ):
            raise ValueError(
                "'electricity:pecd_hydro_profiles:constraints' requires "
                "'clustering:temporal:averaging' to divide a week, e.g. '24h' or "
                f"'168h', got '{temporal.averaging}'."
            )
        return self

    @model_validator(mode="after")
    def check_grid_only_cutout_source(self):
        default_cutout = self.atlite.default_cutout
        cutouts = (
            [default_cutout] if isinstance(default_cutout, str) else default_cutout
        )
        uses_grid = "europe-grid" in cutouts
        on_tyndp_archive = self.data.cutout.source == "tyndp-archive"
        if uses_grid != on_tyndp_archive or (uses_grid and len(cutouts) > 1):
            raise ValueError(
                "'data:cutout:source: tyndp-archive' only hosts the grid-only cutout "
                "'europe-grid', and 'europe-grid' is only available there."
            )
        return self
