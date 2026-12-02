# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT
"""
Plot the EU27 load-weighted hourly price duration curves of electricity and hydrogen
for all planning horizons, compared with the TYNDP 2026 TimeSeries Dashboard outputs.

The hours are weighted by the snapshot weightings, so that results with a lower
temporal resolution are comparable with the hourly dashboard outputs.
"""

import logging

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure

from scripts._helpers import configure_logging, set_scenario_config
from scripts.sb._helpers import add_metadata, get_wscenario

logger = logging.getLogger(__name__)
plt.style.use("bmh")

CARRIERS = {"AC": ("Electricity", 250), "H2": ("Hydrogen", 400)}
MODEL_SOURCE = "Open-TYNDP"
DASHBOARD_SOURCE = "TYNDP 2026 Dashboard Outputs"


def plot_duration_curve(
    ax: plt.Axes, price: pd.Series, weight: pd.Series, source: str, color: str
) -> str:
    """
    Plot the price duration curve and its weighted mean of one source.

    Returns
    -------
    str
        Summary of the weighted mean, the peak and the hours below 1 EUR/MWh.
    """
    order = price.sort_values(ascending=False).index
    mean = price.mul(weight).sum() / weight.sum()
    hours = weight[price < 1].sum()
    ax.plot(weight[order].cumsum(), price[order], color=color, lw=1.5, label=source)
    ax.axhline(mean, color=color, lw=1, ls="--", label=f"{source} mean")
    return (
        f"{source}: mean {mean:.0f} | peak {price.max():.0f} | <1 EUR/MWh {hours:.0f} h"
    )


def plot_price_duration_curves(
    prices: dict[str, dict[int, pd.DataFrame]],
    fn: str,
    scenario: str,
    wscenarios: dict[int, int],
    bench_colors: dict[str, str],
) -> None:
    """
    Plot the price duration curves per carrier (rows) and planning horizon (columns).

    Parameters
    ----------
    prices : dict[str, dict[int, pd.DataFrame]]
        Hourly prices per carrier and snapshot weightings per source and planning horizon.
    fn : str
        Output filename.
    scenario : str
        Scenario name.
    wscenarios : dict[int, int]
        Weather scenario per planning horizon.
    bench_colors : dict[str, str]
        Colors per source.
    """
    years = list(prices[MODEL_SOURCE])
    fig = Figure(figsize=(4.5 * len(years), 8.5))
    FigureCanvasAgg(fig)
    axes = fig.subplots(
        len(CARRIERS), len(years), sharex=True, sharey="row", squeeze=False
    )

    for i, (carrier, (label, ymax)) in enumerate(CARRIERS.items()):
        axes[i, 0].set_ylabel(f"{label} price [EUR/MWh]")
        for j, year in enumerate(years):
            ax = axes[i, j]
            summary = [
                plot_duration_curve(
                    ax,
                    data[year][carrier],
                    data[year].weight,
                    source,
                    bench_colors.get(source, "grey"),
                )
                for source, data in prices.items()
            ]
            ax.text(
                0.98,
                0.95,
                "\n".join(summary),
                transform=ax.transAxes,
                ha="right",
                va="top",
                fontsize=7,
                bbox={"facecolor": "white", "alpha": 0.8, "edgecolor": "none"},
            )
            ax.set_ylim(0, ymax)
            ax.set_title(f"{label} {year} (WS {wscenarios[year]})", fontsize=11)
            axes[-1, j].set_xlabel("Hours (sorted)")

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.95),
        ncol=len(labels),
        frameon=False,
    )
    fig.suptitle(
        f"EU27 load-weighted hourly price duration curves incl. load shedding - "
        f"Scenario {scenario} (y-axis clipped, peaks in labels)",
    )
    fig.tight_layout(rect=(0, 0, 1, 0.92))

    add_metadata(fig, axes[-1, 0])

    fig.savefig(fn, bbox_inches="tight")


if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake(
            "plot_price_duration_curves",
            configfiles="config/test/config.tyndp.yaml",
        )

    configure_logging(snakemake)
    set_scenario_config(snakemake)

    years = [int(year) for year in snakemake.params.planning_horizons]
    sources = {
        MODEL_SOURCE: snakemake.input.results,
        DASHBOARD_SOURCE: snakemake.input.dashboard_data,
    }
    prices = {
        source: {year: pd.read_csv(fn, index_col=0) for year, fn in zip(years, fns)}
        for source, fns in sources.items()
        if fns
    }
    wscenarios = {
        year: get_wscenario(snakemake.params.wscenarios, year) for year in years
    }

    plot_price_duration_curves(
        prices=prices,
        fn=snakemake.output[0],
        scenario=snakemake.params.scenario,
        wscenarios=wscenarios,
        bench_colors=snakemake.params.bench_colors,
    )

    logger.info("Price duration curves plotted successfully")
