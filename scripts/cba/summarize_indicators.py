# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT

"""
Plots the CBA indicator benchmark of one project across the planning horizons of a scenario.

The Open-TYNDP indicators are shown as their weighted value over the weather-scenario runs,
with the minimum and maximum across these runs.
"""

import logging
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.lines import Line2D

from scripts._helpers import configure_logging, set_scenario_config
from scripts.sb._helpers import add_metadata

logger = logging.getLogger(__name__)

INDICATOR_UNITS = {
    "B1_total_system_cost_change": "Meuro/year",
    #    "B2a_co2_variation": "t/year",
    #    "B2a_societal_cost_variation": "Meuro/year",
    #    "B3a_res_capacity_change": "MW",
    #    "B3_res_generation_change": "MWh/year",
    #    "B3_annual_avoided_curtailment": "MWh/year",
    #    "B4a_nox": "kg/year",
    #    "B4b_nh3": "kg/year",
    #    "B4c_sox": "kg/year",
    #    "B4d_pm25": "kg/year",
    #    "B4e_pm10": "kg/year",
    #    "B4f_nmvoc": "kg/year",
}

SOCIETAL_SUBINDEX = {"min": "low", "mean": "central", "max": "high"}


def select_model_value(df: pd.DataFrame, indicator: str) -> float | None:
    """Pick a representative model value for a given indicator."""
    model = df[(df["source"] == "Open-TYNDP") & (df["indicator"] == indicator)]
    if model.empty:
        return None

    for subindex in ["mean", "central", ""]:
        subset = model[model["subindex"] == subindex]
        if not subset.empty:
            return subset["value"].mean()

    return model["value"].mean()


def select_value_by_subindex(
    df: pd.DataFrame, indicator: str, source: str, subindex: str, planning_horizon: int
) -> float | None:
    """Return the mean value for a given indicator/subindex/source."""
    subset = df[
        (df["source"] == source)
        & (df["indicator"] == indicator)
        & (df["subindex"] == subindex)
        & (df["planning_horizon"] == str(planning_horizon))
    ]
    if subset.empty:
        return None
    return float(subset["value"].mean())


def benchmark_range(
    df: pd.DataFrame,
    indicator: str,
    source: str = "TYNDP 2024",
    planning_horizon: int = 0,
) -> tuple[float, float, float] | None:
    """
    Return (min, mean, max) range for a benchmark indicator.

    Parameters
    ----------
    df : pd.DataFrame
        DataFrame containing benchmark indicator data.
    indicator : str
        Indicator key to look up.
    source : str, optional
        Data source label to filter on. Default is "TYNDP 2024".
    planning_horizon : int, optional
        Planning horizons to filter on. Default is 0.

    Returns
    -------
    tuple[float, float, float] or None
        (min, mean, max) values for the indicator, or None if no data.
    """
    benchmark = df[
        (df["source"] == source)
        & (df["indicator"] == indicator)
        & (df["planning_horizon"] == planning_horizon)
    ].copy()
    if benchmark.empty:
        return None

    if indicator == "B2a_societal_cost_variation":
        benchmark = benchmark[benchmark["subindex"].isin(["low", "central", "high"])]
    else:
        benchmark = benchmark[
            benchmark["subindex"].isin(["min", "mean", "max", "explicit"])
        ]

    benchmark = benchmark.assign(
        subindex=benchmark["subindex"].replace({"explicit": "mean"})
    )
    pivot = benchmark.pivot_table(
        index="project_id", columns="subindex", values="value", aggfunc="mean"
    )
    if pivot.empty:
        return None

    mean = pivot.get("mean")
    if mean is None:
        if "min" in pivot.columns:
            mean = pivot["min"]
        elif "max" in pivot.columns:
            mean = pivot["max"]
    if mean is None or mean.empty:
        return None

    mean_val = float(mean.iloc[0])
    min_val = float(pivot.get("min", mean).iloc[0])
    max_val = float(pivot.get("max", mean).iloc[0])
    return min_val, mean_val, max_val


def format_area_subtitle(area: str | None) -> str | None:
    """Map cba.area to a plot subtitle."""
    if not area:
        return None
    mapping = {
        "tyndp": "Impact on whole area of TYNDP Study",
        "entso-e": "Impact on ENTSO-E area",
        "eu27": "Impact on EU27 area",
    }
    return mapping.get(str(area).lower())


def plot_project_benchmarks(
    df: pd.DataFrame,
    output_path: Path,
    project_label: str | None = None,
    area_subtitle: str | None = None,
) -> None:
    """
    Plot one subplot per indicator with its own y-axis and legend.

    Parameters
    ----------
    df : pd.DataFrame
        DataFrame containing indicator data for one project.
    output_path : Path
        File path where the plot is saved.
    project_label : str or None, optional
        Label shown in the plot title. Default is None (no label).
    area_subtitle : str or None, optional
        Subtitle describing the spatial scope of the assessment. Default is None.
    """
    indicators = sorted(df["indicator"].dropna().unique())
    if not indicators:
        logger.info("No benchmark indicators available to plot")
        return

    planning_horizons = sorted(df["planning_horizon"].dropna().unique())
    if not planning_horizons:
        logger.info("No benchmark planning horizon available to plot")
        return

    plot_items = []
    # loop through necessary indicators
    for indicator in INDICATOR_UNITS:
        model_val = select_model_value(df, indicator)
        bench = benchmark_range(df, indicator, "TYNDP 2024", planning_horizons[0])
        if model_val is None or bench is None:
            continue
        plot_items.append(indicator)

    if not plot_items:
        logger.info("No complete benchmark data to plot")
        return

    fig, axes = plt.subplots(
        nrows=1,
        ncols=len(plot_items) * len(planning_horizons),
        figsize=(max(1.7 * len(plot_items), 6), 4.2),
        squeeze=False,
        sharey=True,
    )

    legend_handles = []
    legend_labels = []
    for ax, planning_horizon in zip(axes[0], planning_horizons):
        ax.axhline(0, color="black", linestyle="--", linewidth=1, alpha=0.6)
        ax.set_title(planning_horizon, fontstyle="italic")
        model_range = benchmark_range(df, indicator, "Open-TYNDP", planning_horizon)
        if model_range is None:
            model_min_val, model_mean_val, model_max_val = (0, 0, 0)
        else:
            model_min_val, model_mean_val, model_max_val = model_range
        min_val, mean_val, max_val = benchmark_range(
            df, indicator, "TYNDP 2024", planning_horizon
        )
        ax.errorbar(
            [-0.1],
            [mean_val],
            yerr=[[abs(mean_val - min_val)], [abs(max_val - mean_val)]],
            fmt="x",
            color="gray",
            ecolor="lightgray",
            capsize=3,
        )
        label = "2024 TYNDP (mean ± min/max)"
        if label not in legend_labels:
            legend_handles.append(
                Line2D([0], [0], marker="x", color="gray", linestyle="None")
            )
            legend_labels.append(label)
        ax.errorbar(
            [0.1],
            [model_mean_val],
            yerr=[
                [abs(model_mean_val - model_min_val)],
                [abs(model_max_val - model_mean_val)],
            ],
            fmt="o",
            color="tab:blue",
            ecolor="lightblue",
            capsize=3,
        )
        ax.set_xlim(xmin=-0.5, xmax=0.5)
        label = "Open-TYNDP (mean ± min/max)"
        if label not in legend_labels:
            legend_handles.append(
                Line2D([0], [0], marker="o", color="tab:blue", linestyle="None")
            )
            legend_labels.append(label)
        ax.set_xticks([])
        ylim = ax.get_ylim()
        values = [v for v in ylim if v != 0]
        if values:
            abs_max = max(abs(v) for v in values)
            abs_min = min(abs(v) for v in values)
            if abs_min > 0 and abs_max / abs_min >= 1e3:
                ax.set_yscale("symlog", linthresh=max(abs_min, 1.0))

        units = df.loc[
            (df["indicator"] == indicator) & (df["source"] == "Open-TYNDP"), "units"
        ].dropna()
        if planning_horizons.index(planning_horizon) == 0:
            unit_label = units.iloc[0] if not units.empty else ""
            title = f"{indicator} ({unit_label})" if unit_label else indicator
            ax.set_ylabel(title)

    if project_label:
        fig.suptitle(f"CBA indicator benchmark ({project_label})", y=0.98)
    if area_subtitle:
        fig.text(0.5, 0.92, area_subtitle, ha="center", va="center")
    # Interleaved to account for matplotlib's column-major legend layout.
    other_items = [(h, l) for h, l in zip(legend_handles, legend_labels)]

    if other_items:
        other_handles = [h for h, _ in other_items]
        other_labels = [l for _, l in other_items]
        fig.legend(
            other_handles,
            other_labels,
            loc="lower center",
            bbox_to_anchor=(0.42, -0.02),
            ncol=1,
            frameon=False,
        )
    fig.tight_layout(rect=[0, 0.12, 1, 0.90])
    add_metadata(fig)
    fig.savefig(output_path, dpi=400, bbox_inches="tight")
    plt.close(fig)


def create_plots(df, output_file, area):
    """Create benchmark plots from a per-project or collected indicators file."""
    # planning_horizon=None, area=None

    if df.empty:
        logger.warning("No indicators data to plot")
        return

    output_path = Path(output_file).parent
    project_ids = df.loc[df["source"] == "Open-TYNDP", "project_id"].dropna().unique()
    if output_path.suffix:
        if len(project_ids) == 0:
            logger.info("No model projects found in indicators file")
            return
        project_id = int(project_ids[0])
        project_code_series = df.loc[
            df["project_id"] == project_id, "project_code"
        ].dropna()
        project_code = str(project_code_series.iloc[0])
        project_label = project_code
        project_df = df[df["project_id"] == project_id].copy()
        plot_project_benchmarks(
            project_df, output_path, project_label, format_area_subtitle(area)
        )
    else:
        for project_id in project_ids:
            project_df = df[df["project_id"] == project_id].copy()
            project_id = int(project_id)
            project_code_series = df.loc[
                df["project_id"] == project_id, "project_code"
            ].dropna()
            project_code = str(project_code_series.iloc[0])
            project_label = project_code
            plot_project_benchmarks(
                project_df, output_file, project_label, format_area_subtitle(area)
            )

    logger.info("Benchmark plots saved to %s", output_file)


def weather_scenario_range(runs: pd.DataFrame, weighted: pd.DataFrame) -> pd.DataFrame:
    """
    Return the Open-TYNDP indicators as range across the weather-scenario runs.

    Parameters
    ----------
    runs : pd.DataFrame
        Indicators of the weather-scenario runs.
    weighted : pd.DataFrame
        Indicators weighted over the weather-scenario runs.

    Returns
    -------
    pd.DataFrame
        Open-TYNDP indicators with subindex `min` and `max` across the runs and `mean`
        for the weighted value (`low`, `central`, `high` for the societal cost), and the
        benchmark rows of the weighted indicators.
    """
    keys = ["planning_horizon", "project_id", "project_code", "indicator", "units"]

    def representative(df: pd.DataFrame) -> pd.core.groupby.SeriesGroupBy:
        is_model = (df.source == "Open-TYNDP") & df.subindex.fillna("").isin(
            ["", "mean", "central"]
        )
        return df.loc[is_model].groupby(keys, dropna=False)["value"]

    spread = (
        representative(runs)
        .agg(["min", "max"])
        .join(representative(weighted).first().rename("mean"))
    )
    model = (
        spread.reset_index()
        .melt(id_vars=keys, var_name="subindex", value_name="value")
        .assign(source="Open-TYNDP")
    )
    is_societal = model.indicator == "B2a_societal_cost_variation"
    model.loc[is_societal, "subindex"] = model.loc[is_societal, "subindex"].map(
        SOCIETAL_SUBINDEX
    )
    return pd.concat(
        [model, weighted.loc[weighted.source != "Open-TYNDP"]], ignore_index=True
    )


if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake(
            "summarize_indicators_per_project",
            run="test-NT",
            cba_project="t335",
            configfiles=["config/test/config.tyndp.yaml"],
        )

    configure_logging(snakemake)
    set_scenario_config(snakemake)

    runs = pd.concat(map(pd.read_csv, snakemake.input.indicators), ignore_index=True)
    weighted = pd.concat(map(pd.read_csv, snakemake.input.weighted), ignore_index=True)
    create_plots(
        weather_scenario_range(runs, weighted),
        snakemake.output.plot_file,
        snakemake.params.area,
    )
