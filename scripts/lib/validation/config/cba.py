# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT

"""
Cost-benefit analysis configuration.

See docs in https://open-tyndp.readthedocs.io/en/latest/configuration/#cba_cf
"""

import re
from typing import Any, Literal

from pydantic import BaseModel, Field, field_validator

from scripts.lib.validation.config._base import ConfigModel
from scripts.lib.validation.config.clustering import _TemporalConfig
from scripts.lib.validation.config.solving import _SolvingOptionsConfig


def _validate_solving_options_keys(options: dict[str, Any]) -> dict[str, Any]:
    """
    Reject misspelled CBA solving option names while accepting solving config options.

    This checks that all keys in the provided options dict are valid solving option names,
    while allowing any valid option name from the top-level `solving.options` section.

    This is used to validate both the top-level `cba.solving.options` and the
    `cba.msv_extraction.solving.options`, which have the same valid option names as
    the top-level `solving.options`.
    """
    valid_options = set(_SolvingOptionsConfig.model_fields)
    unknown_options = sorted(set(options) - valid_options)
    if unknown_options:
        valid = ", ".join(sorted(valid_options))
        unknown = ", ".join(unknown_options)
        raise ValueError(
            f"Unknown CBA solving option(s): {unknown}. Valid options are: {valid}"
        )
    return options


class _CbaSocBoundaryProjectsConfig(ConfigModel):
    """Configuration for `cba.storage.soc_boundary_projects` settings."""

    enable: bool = Field(
        False,
        description="Pin the energy level of storage projects at the boundaries between rolling horizon windows, using values from a full-year optimisation of the reference network with the project added. This takes one extra full-year optimisation per project and planning horizon.",
    )
    projects: Literal["all"] | list[str] = Field(
        "all",
        description="Storage projects to pin, e.g. `[s1004]`, or `all` for all storage projects in `cba.projects` whose carrier is not in `cba.storage.cyclic_carriers`.",
    )

    @field_validator("projects")
    @classmethod
    def check_storage_projects(
        cls, projects: Literal["all"] | list[str]
    ) -> Literal["all"] | list[str]:
        """Reject entries that are not storage project codes like `s1004`."""
        if projects != "all" and (
            invalid := [p for p in projects if not re.fullmatch(r"s\d+", p)]
        ):
            raise ValueError(
                f"cba.storage.soc_boundary_projects.projects: {invalid} are not storage project codes like `s1004`."
            )
        return projects


class _CbaStorageConfig(ConfigModel):
    """Configuration for `cba.storage` settings."""

    cyclic_carriers: list[str] = Field(
        default_factory=lambda: ["battery", "home battery"],
        description="Carriers that should remain cyclic (short-term storage). All other store and storage unit carriers automatically receive marginal storage value and have cyclicity disabled.",
    )
    soc_boundary_carriers: list[str] = Field(
        default_factory=lambda: ["hydro-reservoir"],
        description="Store carriers whose energy level is pinned at the boundaries between rolling horizon windows, using values pre-computed from the perfect foresight (full-year) optimisation. The pinned store level is clipped into the existing `e_min_pu` and `e_max_pu` bounds. Only carriers whose storage horizon exceeds the rolling horizon window need this. Therefore hydro-pondage is not listed.",
    )
    soc_boundary_projects: _CbaSocBoundaryProjectsConfig = Field(
        default_factory=_CbaSocBoundaryProjectsConfig,
        description="Storage projects whose energy level is pinned at the boundaries between rolling horizon windows.",
    )
    discount_rate: float = Field(
        default=0.07,
        description="Discount rate used to annualize storage project CAPEX from the CBA storage projects Excel export.",
    )
    default_lifetime: float = Field(
        default=25,
        description="Lifetime (years) used for storage projects with missing or zero operational lifetime.",
    )
    capacity_credit: list[tuple[float, float]] = Field(
        default_factory=lambda: [(0, 1.0)],
        description="Pairs of storage duration (h) and capacity credit (p.u.) of storage projects, linearly interpolated, used for the B9 indicator firm capacity. An override replaces the whole list. The default of 1.0 is an upper bound until ERAA derating factors by storage duration are available.",
    )
    peaker_technology: str = Field(
        "OCGT",
        description="Technology in the processed cost data used as best new entrant peaking unit to monetise the B9 indicator.",
    )
    peaker_annualised_cost: float | None = Field(
        None,
        gt=0,
        description="Annualised fixed cost (EUR/MW/year) of the best new entrant peaking unit used to monetise the B9 indicator. If set, it replaces the value of `peaker_technology` from the processed cost data.",
    )
    coincident_peak_share: dict[str, float] = Field(
        default_factory=lambda: {"default": 1.0},
        description="Share of networks where the local peak coincides with the general peak (p.u.) by country code, used for the B10 indicator. Countries not listed use the `default` key. Upper bound (no TSO data).",
    )
    grid_incremental_investment: dict[str, float] = Field(
        default_factory=lambda: {"default": 24_000.0, "EE": 24_000.0},
        description="Upfront incremental grid investment per MW of peak demand (EUR/MW) by country code, used for the B10 indicator. Countries not listed use the `default` key, which falls back to the EE value. EE: Elering, Eesti elektriülekandevõrgu arengukava 2025-2034, section 9.5, average 330 kV reinforcement cost per MW of new connections (proxy derived for generation connections).",
    )
    grid_lifetime: float = Field(
        default=40,
        description="Lifetime (years) used to annualise the incremental grid investment for the B10 indicator.",
    )
    peak_hours: float = Field(
        default=100,
        gt=0,
        description="Number of highest-load hours per year used for the B9 and B10 indicators. B9: the deferred capacity is the average net discharge of the storage in the highest residual-load hours. B10: the maximum hours the storage is reserved for peak shaving; the peak load shift is the reduction to the load level of this hour, capped by the discharge power and the store energy per peak event.",
    )


class _CbaMsvSolvingConfig(ConfigModel):
    """Configuration for `cba.msv_extraction.solving` settings."""

    options: dict[str, Any] = Field(
        default_factory=dict,
        description="Solving option overrides for MSV extraction. Uses the same option names as the top-level `solving.options` section.",
    )
    solver: dict[str, str] = Field(
        default_factory=lambda: {"name": "highs", "options": "highs-simplex"},
        description="Solver configuration for MSV extraction.",
    )
    solver_options: dict[str, dict[str, Any]] = Field(
        default_factory=dict,
        description="Solver-specific options for MSV extraction.",
    )
    mem_mb: int = Field(
        2_000,
        description="Estimated maximum memory requirement for solving networks (MB).",
    )
    runtime: str = Field("12h", description="Runtime in humanfriendly style.")

    @field_validator("options")
    @classmethod
    def check_options(cls, options: dict[str, Any]) -> dict[str, Any]:
        """Validate CBA MSV solving option names."""
        return _validate_solving_options_keys(options)


class _CbaMsvExtractionConfig(ConfigModel):
    """Configuration for `cba.msv_extraction` settings."""

    resolution: _TemporalConfig = Field(
        default_factory=_TemporalConfig,
        description="Temporal resolution for extraction solve, same structure as `clustering.temporal`. All false uses the native resolution; `averaging` (e.g. '24h') averages over the given offset and `representative` uses every Nth snapshot. Can only coarsen the scenario building resolution, never refine it. Segmentation is not supported.",
    )
    resample_method: Literal["ffill", "interpolate"] = Field(
        default="ffill",
        description="Method for resampling marginal storage values and biomass/biogas bus marginal prices to the target network resolution. Does not apply to the reservoir state of charge, which is interpolated on snapshot period ends.",
    )
    solving: _CbaMsvSolvingConfig = Field(
        default_factory=_CbaMsvSolvingConfig,
        description="Solver configuration overrides for the MSV extraction solve.",
    )

    @field_validator("resolution")
    @classmethod
    def check_no_segmentation(cls, resolution: _TemporalConfig) -> _TemporalConfig:
        """Reject segmentation, which MSV extraction does not support."""
        if resolution.segmentation:
            raise ValueError(
                "cba.msv_extraction.resolution: segmentation is not supported."
            )
        return resolution


class _CbaSolvingConfig(ConfigModel):
    """Configuration for `cba.solving` settings."""

    options: dict[str, Any] = Field(
        default_factory=lambda: {
            "load_shedding": {"enable": True},
            "io_api": "direct",
        },
        description="Solving option overrides for rolling horizon CBA dispatch. Uses the same option names as the top-level `solving.options`.",
    )
    horizon: int = Field(
        168,
        description="Number of snapshots to consider in each rolling-horizon window for CBA project solves.",
    )
    overlap: int = Field(
        0,
        description="Number of snapshots to overlap between rolling-horizon windows for CBA project solves.",
    )
    solver: dict[str, str] = Field(
        default_factory=lambda: {"name": "highs", "options": "highs-simplex"},
        description="Solver configuration.",
    )
    solver_options: dict[str, dict[str, Any]] = Field(
        default_factory=dict,
        description="Solver-specific options.",
    )
    mem_mb: int = Field(
        2_000,
        description="Estimated maximum memory requirement for solving networks (MB).",
    )
    runtime: str = Field("12h", description="Runtime in humanfriendly style.")

    @field_validator("options")
    @classmethod
    def check_options(cls, options: dict[str, Any]) -> dict[str, Any]:
        """Validate CBA rolling-horizon solving option names."""
        return _validate_solving_options_keys(options)


class _CbaSbToCbaConfig(ConfigModel):
    """Configuration for using pre-solved SB networks in the CBA workflow."""

    use_presolved: bool = Field(
        False,
        description="If true, use a pre-solved SB network from an external archive instead of running the SB workflow.",
    )
    sb_version: str | None = Field(
        None,
        description="Version of open_tyndp_prelim to use for pre-solved SB network input in CBA. Use 'latest' or a version from 0.11 tagged as supported in data/tyndp_versions.csv. Older versions model `hydro-reservoir` and `hydro-pondage` as StorageUnits and are not compatible with the 2026 cycle CBA. If not set, `data: open_tyndp_prelim: version` is used.",
    )


class _CbaMarketModelCorrectionsConfig(ConfigModel):
    """Configuration for `cba.market_model_corrections` settings."""

    enable: bool = Field(
        True,
        description="Align the CBA reference network with the TYNDP 2026 CBA market model outputs (installed capacities, electricity demand, capacity factors, hydro inflows, H2 pipelines and must-run). Applies to the NT scenario, for every planning horizon and weather scenario with market model outputs.",
    )
    tolerance: float = Field(
        0.02,
        description="Relative deviation from the market model (relative to the larger value) above which a difference is reported and corrected.",
    )
    must_run_penalty: float = Field(
        1000.0,
        gt=0,
        description="Penalty in EUR per MWh_e below the PEMMDB must-run of TYNDP conventional thermal power plants in the CBA, replacing `conventional: tyndp_must_run_penalty`. The default exceeds the short-run marginal cost of all must-run plants and is below the cost of load shedding, so the must-run is kept unless it would cause load shedding.",
    )


class CbaConfig(BaseModel):
    """Configuration for top level `cba` (cost-benefit analysis) settings."""

    co2_societal_cost: dict[int, dict[str, float]] = Field(
        default_factory=dict,
        description="Dictionary mapping planning horizons to societal costs of CO2 emissions (EUR/t) for 'low', 'central', and 'high' scenarios.",
    )
    planning_horizons: list[int] = Field(
        default_factory=list,
        description="List of planning horizons for which to run cost-benefit analysis.",
    )
    cba_scenario_input: _CbaSbToCbaConfig = Field(
        default_factory=_CbaSbToCbaConfig,
        description="Settings for using pre-solved SB networks as inputs to the CBA workflow.",
    )
    projects: list[str] = Field(
        default_factory=list,
        description="List of project identifiers to evaluate (e.g., 't1-t35').",
    )
    area: Literal["tyndp", "entso-e", "eu27"] = Field(
        default="tyndp",
        description="Geographical area for cost-benefit analysis. Options include 'tyndp', 'entso-e', and 'eu27'.",
    )
    remove_noisy_costs: bool = Field(
        default=True,
        description="If true, use original pre-noise capital and marginal costs for CBA indicators.",
    )
    negative_toot_capacity: Literal["zero", "break"] = Field(
        default="zero",
        description="How to handle TOOT project removal when removing project capacity would make an existing interconnector capacity negative. 'zero' clamps the resulting capacity to zero and continues; 'break' raises an error.",
    )
    market_model_corrections: _CbaMarketModelCorrectionsConfig = Field(
        default_factory=_CbaMarketModelCorrectionsConfig,
        description="Corrections of the CBA reference network towards the TYNDP 2026 CBA market model outputs.",
    )
    storage: _CbaStorageConfig = Field(
        default_factory=_CbaStorageConfig,
        description="Storage configuration for the cost-benefit analysis workflow.",
    )
    global_constraints: dict[str, Literal["keep", "drop", "budget", "price"]] = Field(
        default_factory=lambda: {
            "co2_synfuels_limit": "budget",
            "synfuel_domestic_share *": "budget",
            "biomass_to_liquid_production": "budget",
            "co2_biogenic_capture_limit": "budget",
            "co2_sequestration_limit": "drop",
            "unsustainable biomass limit": "drop",
            "lv_limit": "drop",
            "lc_limit": "drop",
            "biomass limit": "keep",
            "msw limit": "keep",
            "GasLimit": "keep",
            "CO2Limit*": "keep",
        },
        description="Treatment of the annual global constraints of the scenario building network in the rolling horizon dispatch, as mapping from a global constraint name pattern (fnmatch) to a treatment. Every global constraint must match exactly one pattern. 'keep' applies the annual constraint in each window (PyPSA-native types, `co2_atmosphere` and `synfuel_domestic_share` only), 'drop' removes it, and 'budget' limits each window to the contribution of the window's snapshots in the perfect foresight dispatch (custom types `co2_synfuels`, `co2_biogenic_capture`, `synfuel_domestic_share` and `biomass_to_liquid` only), and 'price' removes it and charges its perfect foresight dual as marginal cost of the contributing links (custom types `co2_synfuels`, `co2_biogenic_capture` and `biomass_to_liquid` only; the dual is not unique if the link capacity also binds in the perfect foresight dispatch).",
    )
    constrain_dsr: bool = Field(
        True,
        description="Toggles specific dispatch constraints for DSR units within the CBA workflow.",
    )
    msv_extraction: _CbaMsvExtractionConfig = Field(
        default_factory=_CbaMsvExtractionConfig,
        description="Marginal storage value extraction settings for seasonal storage dispatch.",
    )
    solving: _CbaSolvingConfig = Field(
        default_factory=_CbaSolvingConfig,
        description="Configuration for rolling horizon network optimization. Uses the same structure as the top-level `solving` section.",
    )
