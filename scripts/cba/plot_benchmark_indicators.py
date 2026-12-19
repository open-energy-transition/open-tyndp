# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT
"""
Create benchmark plots for CBA indicators.

Plots the model and reference values of each indicator for one project, or for all projects
of a planning horizon with the accuracy indicators of `make_cba_benchmark`.
"""

from __future__ import annotations

import logging
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.legend import Legend
from matplotlib.lines import Line2D

from scripts._helpers import configure_logging, set_scenario_config
from scripts.cba._helpers import (
    REFERENCE_SOURCE,
    benchmark_range,
    select_model_value,
    select_value_by_subindex,
)
from scripts.sb._helpers import MODEL_SOURCE, add_metadata

logger = logging.getLogger(__name__)


def format_project_label(project_code: str, planning_horizon: str | None) -> str:
    """Format plot title label from project code and planning horizon."""
    if planning_horizon:
        return f"{project_code}_{planning_horizon}"
    return project_code


def format_area_subtitle(area: str | None) -> str | None:
    """Map cba.area to a plot subtitle."""
    if not area:
        return None
    mapping = {
        "tyndp": "Impact of the project on the whole area of the TYNDP Study",
        "entso-e": "Impact of the project on the ENTSO-E area",
        "eu27": "Impact of the project on the EU27 area",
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

    plot_items = []
    for indicator in indicators:
        if indicator == "B2a_societal_cost_variation":
            levels = ["low", "central", "high"]
            has_any = any(
                select_value_by_subindex(df, indicator, src, lvl) is not None
                for src in [MODEL_SOURCE, REFERENCE_SOURCE]
                for lvl in levels
            )
            if has_any:
                plot_items.append(indicator)
            continue

        model_val = select_model_value(df, indicator)
        if model_val is None:
            continue
        plot_items.append(indicator)

    if not plot_items:
        logger.info("No complete benchmark data to plot")
        return

    fig, axes = plt.subplots(
        nrows=1,
        ncols=len(plot_items),
        figsize=(max(1.7 * len(plot_items), 10), 4.2),
        squeeze=False,
        sharey=False,
    )

    legend_handles = []
    legend_labels = []

    for ax, indicator in zip(axes[0], plot_items):
        ax.axhline(0, color="black", linestyle="--", linewidth=1, alpha=0.6)

        if indicator == "B2a_societal_cost_variation":
            levels = ["low", "central", "high"]
            level_colors = {
                "low": "tab:orange",
                "central": "tab:green",
                "high": "tab:red",
            }
            offsets = {"low": -0.1, "central": 0.0, "high": 0.1}
            x = 0.0
            for level in levels:
                model_val = select_value_by_subindex(df, indicator, MODEL_SOURCE, level)
                bench_val = select_value_by_subindex(
                    df, indicator, REFERENCE_SOURCE, level
                )
                if bench_val is not None:
                    ax.scatter(
                        [x + offsets[level]],
                        [bench_val],
                        color=level_colors[level],
                        marker="x",
                        zorder=3,
                    )
                    label = f"2024 TYNDP {level}"
                    if label not in legend_labels:
                        legend_handles.append(
                            Line2D(
                                [0],
                                [0],
                                marker="x",
                                color=level_colors[level],
                                linestyle="None",
                            )
                        )
                        legend_labels.append(label)
                if model_val is not None:
                    ax.scatter(
                        [x + offsets[level]],
                        [model_val],
                        color=level_colors[level],
                        marker="o",
                        zorder=4,
                    )
                    label = f"Open-TYNDP {level}"
                    if label not in legend_labels:
                        legend_handles.append(
                            Line2D(
                                [0],
                                [0],
                                marker="o",
                                color=level_colors[level],
                                linestyle="None",
                            )
                        )
                        legend_labels.append(label)
            ax.set_xticks([])
        else:
            model_range = benchmark_range(df, indicator, source=MODEL_SOURCE)
            bench_range = benchmark_range(df, indicator, source=REFERENCE_SOURCE)

            # Handle missing model_range via single-value fallback (should be rare,
            # since plot_items already required model_val).
            if model_range is None:
                fallback_val = select_model_value(df, indicator)
                if fallback_val is None:
                    continue
                model_min_val = model_mean_val = model_max_val = float(fallback_val)
            else:
                model_min_val, model_mean_val, model_max_val = model_range

            # Draw TYNDP benchmark only if present
            if bench_range is not None:
                min_val, mean_val, max_val = bench_range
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

            # Draw Open-TYNDP (always expected for plot_items)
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
            (df["indicator"] == indicator) & (df["source"] == MODEL_SOURCE), "units"
        ].dropna()
        unit_label = units.iloc[0] if not units.empty else ""
        title = f"{indicator} ({unit_label})" if unit_label else indicator
        ax.set_ylabel(title)

    if project_label:
        fig.suptitle(f"CBA indicator benchmark ({project_label})", y=0.98)
    if area_subtitle:
        fig.text(0.5, 0.92, area_subtitle, ha="center", va="center")
    # Interleaved to account for matplotlib's column-major legend layout.
    b2a_order = [
        "2024 TYNDP low",
        "Open-TYNDP low",
        "2024 TYNDP central",
        "Open-TYNDP central",
        "2024 TYNDP high",
        "Open-TYNDP high",
    ]
    b2a_items = [
        (h, l) for h, l in zip(legend_handles, legend_labels) if l in b2a_order
    ]
    other_items = [
        (h, l) for h, l in zip(legend_handles, legend_labels) if l not in b2a_order
    ]

    if b2a_items:
        b2a_map = {l: h for h, l in b2a_items}
        ordered_b2a = [(b2a_map[l], l) for l in b2a_order if l in b2a_map]
        b2a_handles = [h for h, _ in ordered_b2a]
        b2a_labels = [l for _, l in ordered_b2a]
        fig.legend(
            b2a_handles,
            b2a_labels,
            loc="lower center",
            bbox_to_anchor=(0.4, -0.02),
            ncol=3,
            frameon=False,
        )

    if other_items:
        other_handles = [h for h, _ in other_items]
        other_labels = [l for _, l in other_items]
        fig.legend(
            other_handles,
            other_labels,
            loc="lower center",
            bbox_to_anchor=(0.12, -0.02),
            ncol=1,
            frameon=False,
        )
    fig.tight_layout(rect=[0, 0.12, 1, 0.90])
    add_metadata(fig)
    fig.savefig(output_path, dpi=400, bbox_inches="tight")
    plt.close(fig)


def plot_summary_projects_benchmark(
    project_values: pd.DataFrame,
    kpis: pd.DataFrame,
    output_path: Path,
    planning_horizon: str,
    bench_colors: dict[str, str],
    area_subtitle: str | None = None,
) -> None:
    """
    Plot one subplot per CBA indicator for a planning horizon, coloured by project type.

    Parameters
    ----------
    project_values : pd.DataFrame
        Compared values of both sources, as written by `make_cba_benchmark`.
    kpis : pd.DataFrame
        Accuracy indicators, as written by `make_cba_benchmark`.
    output_path : Path
        Output file path of the plot.
    planning_horizon : str
        Planning horizon to plot.
    bench_colors : dict[str, str]
        Colors per project type.
    area_subtitle : str, optional
        Subtitle describing the spatial scope. Default is None.
    """
    project_values = project_values[
        project_values.planning_horizon == planning_horizon
    ].dropna(subset=[MODEL_SOURCE, REFERENCE_SOURCE])
    if project_values.empty:
        logger.info("Incomplete benchmark data to plot")
        return
    kpis = kpis[kpis.planning_horizon == planning_horizon].set_index(
        ["indicator", "project_type"]
    )
    colors = {
        t: bench_colors.get(t, "grey")
        for t in sorted(project_values.project_type.unique())
    }

    n_indicators = project_values.indicator.nunique()
    ncols = min(4, n_indicators)
    nrows = (n_indicators + ncols - 1) // ncols
    fig, axes = plt.subplots(
        nrows=nrows,
        ncols=ncols,
        figsize=(3.6 * ncols, 3.7 * nrows),
        squeeze=False,
    )

    legends: dict[plt.Axes, Legend] = {}
    titles: dict[plt.Axes, str] = {}
    for ax, (indicator, df) in zip(axes.flatten(), project_values.groupby("indicator")):
        for project_type, df_type in df.groupby("project_type"):
            ax.scatter(
                df_type[REFERENCE_SOURCE],
                df_type[MODEL_SOURCE],
                s=20,
                color=colors[project_type],
                alpha=0.6,
                edgecolor="white",
                linewidth=0.5,
            )
        ax.axline(
            (0, 0), slope=1, color="black", linestyle="--", linewidth=1, alpha=0.5
        )

        combined = [
            abs(v) for v in (*df[REFERENCE_SOURCE], *df[MODEL_SOURCE]) if v != 0
        ]
        if combined:
            abs_max = max(combined)
            abs_min = min(combined)
            if abs_min > 0 and abs_max / abs_min >= 1e3:
                linthresh = max(abs_min, 1.0)
                ax.set_xscale("symlog", linthresh=linthresh)
                ax.set_yscale("symlog", linthresh=linthresh)

        lims = (*ax.get_xlim(), *ax.get_ylim())
        ax.set_xlim(min(lims), max(lims))
        ax.set_ylim(min(lims), max(lims))
        ax.set_aspect("equal", adjustable="box")

        ax.set_xlabel(REFERENCE_SOURCE, fontsize=7)
        ax.set_ylabel(MODEL_SOURCE, fontsize=7)
        ax.tick_params(axis="both", labelsize=6)
        ax.axhline(0, color="gray", linewidth=0.5, alpha=0.4)
        ax.axvline(0, color="gray", linewidth=0.5, alpha=0.4)
        ax.grid(alpha=0.3)

        handles = [
            Line2D(
                [],
                [],
                marker="o",
                markersize=4,
                linestyle="",
                color=colors[project_type],
                label=f"{project_type} (n = {row.Pairs}): "
                f"{row.sMAPE:.0%} / {row.sMdAPE:.0%}",
            )
            for project_type, row in kpis.loc[indicator].iterrows()
        ]
        legends[ax] = ax.legend(
            handles=handles,
            loc="lower center",
            bbox_to_anchor=(0.5, 1),
            fontsize=6,
            frameon=False,
            labelspacing=0.8,
            handlelength=1,
            handletextpad=0.3,
            borderaxespad=0.2,
        )
        titles[ax] = f"{indicator} ({df.units.iloc[0]})"

    renderer = fig.canvas.get_renderer()
    legend_height = max(
        legend.get_window_extent(renderer).height for legend in legends.values()
    )
    for ax, title in titles.items():
        ax.set_title(title, fontsize=9, pad=legend_height * 72 / fig.dpi + 5)

    for ax in axes.flatten()[n_indicators:]:
        ax.axis("off")

    fig.suptitle(
        f"Benchmark of indicators across all projects ({planning_horizon})", y=0.995
    )
    if area_subtitle:
        fig.text(0.5, 0.965, area_subtitle, ha="center", va="center", fontsize=9)
    fig.text(
        0.5,
        0.945,
        "Legend: project type (n = project pairs): sMAPE / sMdAPE",
        ha="center",
        va="center",
        fontsize=8,
    )

    fig.tight_layout(rect=[0, 0, 1, 0.94], h_pad=2)
    add_metadata(fig)
    fig.savefig(output_path, dpi=400, bbox_inches="tight")
    plt.close(fig)


def create_plots(
    indicators_file: str | Path,
    output_path: str | Path,
    planning_horizon: int | str | None = None,
    area: str | None = None,
) -> None:
    """
    Create benchmark plots from a per-project or collected indicators file.

    Parameters
    ----------
    indicators_file : str or Path
        Path to the CSV file containing indicator data.
    output_path : str or Path
        Output file path or directory for the generated plots.
    planning_horizon : int or str, optional
        Planning horizon used to label project. Default is None.
    area : str or None, optional
        Spatial scope identifier passed to format_area_subtitle. Default is None.
    """
    output_path = Path(output_path)
    output_dir = output_path if output_path.suffix == "" else output_path.parent
    output_dir.mkdir(parents=True, exist_ok=True)

    indicators_file = Path(indicators_file)
    if indicators_file.stat().st_size == 0:
        logger.warning("Indicators file is empty: %s", indicators_file)
        return
    try:
        df = pd.read_csv(indicators_file)
    except pd.errors.EmptyDataError:
        logger.warning("Indicators file is empty: %s", indicators_file)
        return
    if df.empty:
        logger.warning("No indicators data to plot")
        return

    if "source" not in df.columns:
        df["source"] = MODEL_SOURCE

    project_codes = (
        df.loc[df["source"] == MODEL_SOURCE, "project_code"].dropna().unique()
    )
    if output_path.suffix:
        if len(project_codes) == 0:
            logger.info("No model projects found in indicators file")
            return
        project_code = project_codes[0]
        project_label = format_project_label(project_code, planning_horizon)
        project_df = df[df["project_code"] == project_code].copy()
        plot_project_benchmarks(
            project_df, output_path, project_label, format_area_subtitle(area)
        )
    else:
        for project_code in project_codes:
            project_df = df[df["project_code"] == project_code].copy()
            suffix = f"_{planning_horizon}" if planning_horizon else ""
            output_file = output_dir / f"project_{project_code}{suffix}.png"
            project_label = format_project_label(project_code, planning_horizon)
            plot_project_benchmarks(
                project_df, output_file, project_label, format_area_subtitle(area)
            )

    logger.info("Benchmark plots saved to %s", output_dir)


if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake(
            "plot_cba_benchmark",
            run="test-NT",
            cba_project="t335",
            horizon="2030",
            configfiles=["config/test/config.tyndp.yaml"],
        )
        # snakemake = mock_snakemake(
        #     "plot_summary_projects_benchmark",
        #     run="NT",
        #     horizon="2030",
        #     configfiles=["config/test/config.tyndp.yaml"],
        # )

    configure_logging(snakemake)
    set_scenario_config(snakemake)

    planning_horizon = snakemake.wildcards.get("horizon")
    area = snakemake.params.area

    if "cba_project" in snakemake.wildcards.keys():
        output_target = snakemake.output.get("plot_file") or snakemake.output.plot_dir
        create_plots(snakemake.input.indicators, output_target, planning_horizon, area)
    else:
        project_values = pd.read_csv(
            snakemake.input.project_values, dtype={"planning_horizon": str}
        )
        kpis = pd.read_csv(snakemake.input.kpis, dtype={"planning_horizon": str})
        if project_values.empty:
            logger.warning(
                "No indicators for summary plot: %s", snakemake.output.plot_file
            )
        else:
            plot_summary_projects_benchmark(
                project_values,
                kpis,
                Path(snakemake.output.plot_file),
                planning_horizon,
                snakemake.params.bench_colors,
                format_area_subtitle(area),
            )
