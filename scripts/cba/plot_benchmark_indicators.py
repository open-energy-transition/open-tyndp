# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT
"""
Create benchmark plots for CBA indicators.

Plots the model and reference values of each indicator for one project, or for all projects
of a planning horizon with the accuracy indicators of `make_cba_benchmark`. The plot of all
projects is also written as an interactive HTML page, with zoom, a full-screen view per
indicator and the project code and values on hover.
"""

import logging
import math
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import plotly.graph_objects as go
from matplotlib.legend import Legend
from matplotlib.lines import Line2D
from matplotlib.scale import SymmetricalLogTransform
from matplotlib.ticker import SymmetricalLogLocator

from scripts._helpers import configure_logging, set_scenario_config
from scripts.cba._helpers import (
    REFERENCE_SOURCE,
    benchmark_range,
    select_model_value,
    select_value_by_subindex,
    symlog_threshold,
)
from scripts.sb._helpers import MODEL_SOURCE, add_metadata, get_version

logger = logging.getLogger(__name__)

KPIS_LEGEND = "Legend: project type (n = project pairs): sMAPE / sMdAPE"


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
        bench = benchmark_range(df, indicator, source=REFERENCE_SOURCE)
        if model_val is None or bench is None:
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
                    label = f"{REFERENCE_SOURCE} {level}"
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
                    label = f"{MODEL_SOURCE} {level}"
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
            if model_range is None:
                model_min_val, model_mean_val, model_max_val = (0, 0, 0)
            else:
                model_min_val, model_mean_val, model_max_val = model_range

            min_val, mean_val, max_val = benchmark_range(
                df, indicator, source=REFERENCE_SOURCE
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

            label = f"{REFERENCE_SOURCE} (mean ± min/max)"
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

            label = f"{MODEL_SOURCE} (mean ± min/max)"
            if label not in legend_labels:
                legend_handles.append(
                    Line2D([0], [0], marker="o", color="tab:blue", linestyle="None")
                )
                legend_labels.append(label)
            ax.set_xticks([])

        linthresh = symlog_threshold(pd.Series(ax.get_ylim()))
        if linthresh:
            ax.set_yscale("symlog", linthresh=linthresh)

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
        f"{source} {level}"
        for level in ["low", "central", "high"]
        for source in [REFERENCE_SOURCE, MODEL_SOURCE]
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


def select_summary_data(
    project_values: pd.DataFrame,
    kpis: pd.DataFrame,
    planning_horizon: str,
    bench_colors: dict[str, str],
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, str]]:
    """
    Select the compared values and accuracy indicators of a planning horizon.

    Parameters
    ----------
    project_values : pd.DataFrame
        Compared values of both sources, as written by `make_cba_benchmark`.
    kpis : pd.DataFrame
        Accuracy indicators, as written by `make_cba_benchmark`.
    planning_horizon : str
        Planning horizon to select.
    bench_colors : dict[str, str]
        Colors per project type.

    Returns
    -------
    tuple[pd.DataFrame, pd.DataFrame, dict[str, str]]
        Complete compared values of the planning horizon, its accuracy indicators indexed by
        indicator and project type, and the color of each project type.
    """
    project_values = project_values[
        project_values.planning_horizon == planning_horizon
    ].dropna(subset=[MODEL_SOURCE, REFERENCE_SOURCE])
    kpis = kpis[
        (kpis.planning_horizon == planning_horizon) & (kpis.Pairs > 0)
    ].set_index(["indicator", "project_type"])
    colors = {
        t: bench_colors.get(t, "grey")
        for t in sorted(project_values.project_type.unique())
    }
    return project_values, kpis, colors


def format_symlog_tick(value: float) -> str:
    """Format a symlog tick, a power of ten or zero, as HTML."""
    if value == 0:
        return "0"
    sign = "−" if value < 0 else ""
    return f"{sign}10<sup>{math.log10(abs(value)):.0f}</sup>"


def format_kpis(kpis: pd.DataFrame, indicator: str) -> dict[str, str]:
    """Return the label of each project type for `indicator`, in the format of `KPIS_LEGEND`."""
    return {
        project_type: f"{project_type} (n = {row.Pairs}): "
        f"{row.sMAPE:.0%} / {row.sMdAPE:.0%}"
        for project_type, row in kpis.loc[indicator].iterrows()
    }


def plot_summary_projects_benchmark(
    project_values: pd.DataFrame,
    kpis: pd.DataFrame,
    colors: dict[str, str],
    output_path: Path,
    planning_horizon: str,
    area_subtitle: str | None = None,
) -> None:
    """
    Plot one subplot per CBA indicator for a planning horizon, coloured by project type.

    Parameters
    ----------
    project_values : pd.DataFrame
        Compared values of the planning horizon, as returned by `select_summary_data`.
    kpis : pd.DataFrame
        Accuracy indicators of the planning horizon, as returned by `select_summary_data`.
    colors : dict[str, str]
        Colors per project type.
    output_path : Path
        Output file path of the plot.
    planning_horizon : str
        Planning horizon of the plot title.
    area_subtitle : str, optional
        Subtitle describing the spatial scope. Default is None.
    """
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

        linthresh = symlog_threshold(df[[REFERENCE_SOURCE, MODEL_SOURCE]].stack())
        if linthresh:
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
                label=label,
            )
            for project_type, label in format_kpis(kpis, indicator).items()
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
        KPIS_LEGEND,
        ha="center",
        va="center",
        fontsize=8,
    )

    fig.tight_layout(rect=[0, 0, 1, 0.94], h_pad=2)
    add_metadata(fig)
    fig.savefig(output_path, dpi=400, bbox_inches="tight")
    plt.close(fig)


def plot_indicator_figure(
    df: pd.DataFrame, kpis: pd.DataFrame, colors: dict[str, str]
) -> go.Figure:
    """Return the interactive scatter plot of one CBA indicator, with one trace per project type."""
    indicator = df.indicator.iloc[0]
    unit = df.units.iloc[0]
    values = df[[REFERENCE_SOURCE, MODEL_SOURCE]]
    axis = dict(constrain="domain")
    linthresh = symlog_threshold(values.stack())
    if linthresh:
        transform = SymmetricalLogTransform(base=10, linthresh=linthresh, linscale=1)
        values = values.apply(transform.transform)
    low, high = values.min().min(), values.max().max()
    pad = 0.05 * (high - low) or 1.0
    lims = [low - pad, high + pad]
    if linthresh:
        ticks = SymmetricalLogLocator(base=10, linthresh=linthresh).tick_values(
            *transform.inverted().transform(lims)
        )
        axis |= dict(
            tickmode="array",
            tickvals=transform.transform(ticks),
            ticktext=[format_symlog_tick(t) for t in ticks],
        )

    fig = go.Figure()
    for project_type, df_type in df.groupby("project_type"):
        difference = df_type[MODEL_SOURCE] - df_type[REFERENCE_SOURCE]
        fig.add_scatter(
            x=values.loc[df_type.index, REFERENCE_SOURCE],
            y=values.loc[df_type.index, MODEL_SOURCE],
            mode="markers",
            name=project_type,
            marker=dict(
                color=colors[project_type],
                opacity=0.7,
                line=dict(color="white", width=0.5),
            ),
            customdata=df_type[["project_code", REFERENCE_SOURCE, MODEL_SOURCE]].assign(
                difference=difference
            ),
            hovertemplate=(
                f"<b>%{{customdata[0]}}</b> (%{{fullData.name}})<br>"
                f"{REFERENCE_SOURCE}: %{{customdata[1]:,.2f}} {unit}<br>"
                f"{MODEL_SOURCE}: %{{customdata[2]:,.2f}} {unit}<br>"
                f"Difference: %{{customdata[3]:+,.2f}} {unit}<extra></extra>"
            ),
        )

    fig.add_shape(
        type="line",
        x0=lims[0],
        y0=lims[0],
        x1=lims[1],
        y1=lims[1],
        line=dict(color="black", dash="dash", width=1),
        opacity=0.5,
        layer="below",
    )
    fig.add_annotation(
        text="<br>".join(format_kpis(kpis, indicator).values()),
        xref="paper",
        yref="paper",
        x=0.02,
        y=0.98,
        xanchor="left",
        yanchor="top",
        align="left",
        showarrow=False,
        bgcolor="rgba(255, 255, 255, 0.8)",
        font_size=10,
    )
    fig.update_layout(
        template="plotly_white",
        title=dict(text=f"{indicator} ({unit})", x=0.5, font_size=14),
        xaxis=dict(title=REFERENCE_SOURCE, range=lims, **axis),
        yaxis=dict(title=MODEL_SOURCE, range=lims, scaleanchor="x", **axis),
        legend=dict(orientation="h", y=-0.2),
        margin=dict(l=60, r=20, t=50, b=60),
    )
    return fig


def plot_summary_projects_benchmark_html(
    project_values: pd.DataFrame,
    kpis: pd.DataFrame,
    colors: dict[str, str],
    output_path: Path,
    planning_horizon: str,
    area_subtitle: str | None = None,
) -> None:
    """
    Write an interactive HTML page with one zoomable plot per CBA indicator for a planning horizon.

    Hovering a marker shows the project, both values and their difference. Each plot has a
    button to show it in full screen.

    Parameters
    ----------
    project_values : pd.DataFrame
        Compared values of the planning horizon, as returned by `select_summary_data`.
    kpis : pd.DataFrame
        Accuracy indicators of the planning horizon, as returned by `select_summary_data`.
    colors : dict[str, str]
        Colors per project type.
    output_path : Path
        Output file path of the HTML page.
    planning_horizon : str
        Planning horizon of the page title.
    area_subtitle : str, optional
        Subtitle describing the spatial scope. Default is None.
    """
    config = {"displaylogo": False, "responsive": True, "scrollZoom": True}
    cards = [
        '<div class="card"><button title="Full screen">&#x26F6;</button>'
        + plot_indicator_figure(df, kpis, colors).to_html(
            full_html=False,
            include_plotlyjs=i == 0,
            config=config,
            default_height="420px",
        )
        + "</div>"
        for i, (_, df) in enumerate(project_values.groupby("indicator"))
    ]
    title = f"Benchmark of indicators across all projects ({planning_horizon})"
    subtitles = "\n".join(
        f"<p>{text}</p>" for text in filter(None, [area_subtitle, KPIS_LEGEND])
    )
    output_path.write_text(
        f"""<!DOCTYPE html>
<html>
<head>
<meta charset="utf-8">
<title>{title}</title>
<style>
body {{ font-family: sans-serif; margin: 1rem; }}
h1 {{ font-size: 1.2rem; margin: 0; }}
p {{ color: #555; font-size: 0.9rem; }}
.grid {{ display: grid; grid-template-columns: repeat(auto-fill, minmax(420px, 1fr)); gap: 1rem; }}
.card {{ position: relative; background: white; border: 1px solid #ddd; border-radius: 6px; }}
.card button {{ position: absolute; top: 6px; left: 6px; z-index: 10; cursor: pointer; }}
.card:fullscreen .plotly-graph-div {{ height: 100vh !important; }}
footer {{ text-align: right; font-size: 0.8rem; opacity: 0.7; margin-top: 1rem; }}
</style>
</head>
<body>
<h1>{title}</h1>
{subtitles}
<div class="grid">
{"".join(cards)}
</div>
<footer>version: {get_version()}</footer>
<script>
document.querySelectorAll(".card button").forEach((button) => {{
  button.onclick = () => document.fullscreenElement
    ? document.exitFullscreen()
    : button.parentElement.requestFullscreen();
}});
</script>
</body>
</html>
""",
        encoding="utf-8",
    )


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
        plots = [
            (plot_summary_projects_benchmark, Path(snakemake.output.plot_file)),
            (plot_summary_projects_benchmark_html, Path(snakemake.output.plot_html)),
        ]
        if not project_values.empty:
            project_values, kpis, colors = select_summary_data(
                project_values, kpis, planning_horizon, snakemake.params.bench_colors
            )
        if project_values.empty:
            logger.warning(
                "No indicators for summary plot, writing empty outputs: %s",
                snakemake.output.plot_file,
            )
            for _, output_path in plots:
                output_path.touch()
        else:
            area_subtitle = format_area_subtitle(area)
            for plot, output_path in plots:
                plot(
                    project_values,
                    kpis,
                    colors,
                    output_path,
                    planning_horizon,
                    area_subtitle,
                )
