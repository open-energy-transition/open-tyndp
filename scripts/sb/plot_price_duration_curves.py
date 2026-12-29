# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT
"""
Plot the EU27 load-weighted hourly price duration curves of electricity and hydrogen
of a scenario, compared with the TYNDP 2024 Market Model Outputs.

The hours are weighted by the snapshot weightings, so that the mean prices of results
with a lower temporal resolution are comparable with the hourly Market Model Outputs. The
averaging flattens the price peaks and the low prices of these results.

Outputs
-------
Each figure shows electricity and hydrogen, with one column per planning horizon.

- `price_duration_curves_EU27.pdf`: including load shedding, with a clipped y-axis.
- `price_duration_curves_EU27_excl_shed.pdf`: excluding the load shedding hours of each zone, with a clipped y-axis.
- `price_duration_curves_EU27_excl_shed_full.pdf`: excluding the load shedding hours of each zone, over the full price range.
"""

import logging

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure

from scripts._helpers import (
    configure_logging,
    get_snapshots,
    set_scenario_config,
)
from scripts.sb._helpers import EXCL_SHED, MODEL_SOURCE, add_metadata
from scripts.sb.make_benchmark import SOURCES_MAP

logger = logging.getLogger(__name__)
plt.style.use("bmh")

CARRIERS = {"AC": ("Electricity", 250), "H2": ("Hydrogen", 400)}


def plot_duration_curve(
    ax: plt.Axes, price: pd.Series, weight: pd.Series, source: str, color: str
) -> None:
    """
    Plot the price duration curve and its weighted mean of one source.

    The legend label holds the weighted mean, the peak and the hours below 1 EUR/MWh.
    Hours without price, with load shedding in all zones, are left out.
    """
    price = price.dropna()
    weight = weight[price.index]
    order = price.sort_values(ascending=False).index
    mean = price.mul(weight).sum() / weight.sum()
    hours = weight[price < 1].sum()
    label = (
        f"{source}\n(EU27 avg. {mean:.1f} EUR/MWh, "
        f"peak {price.max():.0f}, <1 EUR/MWh: {hours:.0f} h)"
    )
    ax.step(
        [0, *weight[order].cumsum()],
        [price.max(), *price[order]],
        where="pre",
        color=color,
        lw=1.5,
        label=label,
    )
    ax.axhline(mean, color=color, lw=1, ls="--")


def plot_price_duration_curves(
    panels: dict[str, dict[str, pd.DataFrame]],
    fn: str,
    title: str,
    bench_colors: dict[str, str],
    excl_shed: bool = False,
    clip: bool = True,
) -> None:
    """
    Plot the price duration curves per carrier (rows) and panel (columns).

    Parameters
    ----------
    panels : dict[str, dict[str, pd.DataFrame]]
        Hourly prices per carrier and weights in hours, per column title and source.
    fn : str
        Output filename.
    title : str
        End of the figure title.
    bench_colors : dict[str, str]
        Colors per source.
    excl_shed : bool, default False
        Whether to plot the prices excluding load shedding.
    clip : bool, default True
        Whether to clip the y-axis, with the same limit for all panels of a carrier.
    """
    suffix = EXCL_SHED if excl_shed else ""
    nrows, ncols = len(CARRIERS), len(panels)
    fig = Figure(figsize=(max(6 * ncols, 9), 4.5 * nrows))
    FigureCanvasAgg(fig)
    axes = fig.subplots(
        nrows, ncols, sharex=True, sharey="row" if clip else False, squeeze=False
    )

    for i, (carrier, (label, ymax)) in enumerate(CARRIERS.items()):
        axes[i, 0].set_ylabel(f"{label} price [EUR/MWh]")
        for ax, (column, prices) in zip(axes[i], panels.items()):
            for source, df in prices.items():
                plot_duration_curve(
                    ax, df[carrier + suffix], df.weight, source, bench_colors[source]
                )
            ax.set_ylim(0, ymax if clip else None)
            ax.set_title(f"{label} - {column}")
            ax.legend(loc="upper right", fontsize=8, frameon=True, facecolor="white")

    for ax in axes[-1]:
        ax.set_xlabel("Hours (sorted)")
    fig.suptitle(f"EU27 Price Duration Curves - {title}", fontsize=16)
    fig.tight_layout()

    shedding = (
        "excluding the load shedding hours of each zone"
        if excl_shed
        else "including load shedding"
    )
    note = [f"Hourly EU27 prices weighted by demand, {shedding}."]
    if clip:
        note.append("The y-axis is clipped, the legend gives the peak prices.")

    add_metadata(
        fig,
        axes[-1, 0],
        model_col=MODEL_SOURCE,
        rfc_source=SOURCES_MAP["market_out"],
        note=note,
    )

    fig.savefig(fn, bbox_inches="tight")


if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake(
            "plot_price_duration_curves",
            opts="",
            clusters="all",
            sector_opts="",
        )

    configure_logging(snakemake)
    set_scenario_config(snakemake)

    cyear = get_snapshots(snakemake.params.snapshots)[0].year
    panels = {
        f"Year {horizon}": {
            MODEL_SOURCE: pd.read_csv(results, index_col=0),
            SOURCES_MAP["market_out"]: pd.read_csv(mm_data, index_col=0),
        }
        for horizon, results, mm_data in zip(
            snakemake.params.planning_horizons,
            snakemake.input.results,
            snakemake.input.mm_data,
        )
    }

    for fn, excl_shed, clip in [
        (snakemake.output.incl_shed, False, True),
        (snakemake.output.excl_shed, True, True),
        (snakemake.output.excl_shed_full, True, False),
    ]:
        plot_price_duration_curves(
            panels=panels,
            fn=fn,
            title=f"Scenario {snakemake.params.scenario} - CY {cyear}",
            bench_colors=snakemake.params.bench_colors,
            excl_shed=excl_shed,
            clip=clip,
        )

    logger.info("Price duration curves plotted successfully")
