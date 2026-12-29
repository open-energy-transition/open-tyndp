# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT
"""
Plot the EU27 load-weighted hourly price duration curves of electricity and hydrogen
of a scenario, compared with the TYNDP TimeSeries Dashboard outputs.

The hours are weighted by the snapshot weightings, so that the mean prices of results
with a lower temporal resolution are comparable with the hourly dashboard outputs. The
averaging flattens the price peaks and the low prices of these results.

Outputs
-------
- `price_duration_curves_EU27_{horizon}.pdf`: weather scenarios of one planning horizon.
- `price_duration_curves_EU27_cluster{n}.pdf`: planning horizons for one weather scenario
  cluster, the position of the weather scenario in the configured weights from 0.
- `price_duration_curves_EU27_weighted.pdf`: planning horizons with the pooled hours of
  their weather scenarios, multiplied by the weights of the weather scenarios.
"""

import logging
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure

from scripts._helpers import (
    configure_logging,
    select_weather_scenarios,
    set_scenario_config,
)
from scripts.sb._helpers import MODEL_SOURCE, add_metadata
from scripts.sb.make_benchmark import SOURCES_MAP

logger = logging.getLogger(__name__)
plt.style.use("bmh")

CARRIERS = {"AC": ("Electricity", 250), "H2": ("Hydrogen", 400)}


def get_weather_scenario_runs(
    weather_scenarios: dict, horizons: list[int]
) -> pd.DataFrame:
    """
    Return the weather-scenario runs of a scenario with their cluster and weight.

    Parameters
    ----------
    weather_scenarios : dict
        Configuration of the representative weather scenarios.
    horizons : list[int]
        Planning horizons of the scenario.

    Returns
    -------
    pd.DataFrame
        Columns ``horizon``, ``weather_scenario``, ``weight`` (summing to one per
        horizon) and ``cluster``, in the order of ``select_weather_scenarios``.
    """
    runs = select_weather_scenarios(weather_scenarios, horizons)
    clusters = {
        (int(horizon), int(ws)): cluster
        for horizon, weights in weather_scenarios["weights"].items()
        for cluster, ws in enumerate(weights)
    }
    return runs.assign(
        weight=runs.weight / runs.groupby("horizon").weight.transform("sum"),
        cluster=[clusters[key] for key in zip(runs.horizon, runs.weather_scenario)],
    )


def pool_prices(prices: pd.Series, weights: pd.Series) -> dict[str, pd.DataFrame]:
    """Join the hourly prices of several weather scenarios per source and scale their hours by ``weights``."""
    return {
        source: pd.concat(
            [
                df[source].assign(weight=df[source].weight * weight)
                for df, weight in zip(prices, weights)
            ],
            ignore_index=True,
        )
        for source in prices.iloc[0]
    }


def plot_duration_curve(
    ax: plt.Axes, price: pd.Series, weight: pd.Series, source: str, color: str
) -> None:
    """
    Plot the price duration curve and its weighted mean of one source.

    The legend label holds the weighted mean, the peak and the hours below 1 EUR/MWh.
    """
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
    fn: Path,
    title: str,
    bench_colors: dict[str, str],
) -> None:
    """
    Plot the price duration curves per carrier (rows) and panel (columns).

    Parameters
    ----------
    panels : dict[str, dict[str, pd.DataFrame]]
        Hourly prices per carrier and weights in hours, per column title and source.
    fn : Path
        Output filename.
    title : str
        End of the figure title.
    bench_colors : dict[str, str]
        Colors per source.
    """
    nrows, ncols = len(CARRIERS), len(panels)
    fig = Figure(figsize=(max(6 * ncols, 9), 4.5 * nrows))
    FigureCanvasAgg(fig)
    axes = fig.subplots(nrows, ncols, sharex=True, sharey="row", squeeze=False)

    for i, (carrier, (label, ymax)) in enumerate(CARRIERS.items()):
        axes[i, 0].set_ylabel(f"{label} price [EUR/MWh]")
        for ax, (column, prices) in zip(axes[i], panels.items()):
            for source, df in prices.items():
                plot_duration_curve(
                    ax, df[carrier], df.weight, source, bench_colors[source]
                )
            ax.set_ylim(0, ymax)
            ax.set_title(f"{label} - {column}")
            ax.legend(loc="upper right", fontsize=8, frameon=True, facecolor="white")

    for ax in axes[-1]:
        ax.set_xlabel("Hours (sorted)")
    fig.suptitle(f"EU27 Price Duration Curves - {title}", fontsize=16)
    fig.tight_layout()

    add_metadata(
        fig,
        axes[-1, 0],
        model_col=MODEL_SOURCE,
        rfc_source=SOURCES_MAP["dashboard_out"],
        note=[
            "Hourly EU27 prices weighted by demand, including load shedding.",
            "The y-axis is clipped, the legend gives the peak prices.",
        ],
    )

    fig.savefig(fn, bbox_inches="tight")


def plot_scenario(
    runs: pd.DataFrame,
    prices: list[dict[str, pd.DataFrame]],
    output_dir: Path,
    scenario: str,
    bench_colors: dict[str, str],
) -> None:
    """
    Plot the figures per planning horizon, per weather scenario cluster and weighted.

    Parameters
    ----------
    runs : pd.DataFrame
        Weather-scenario runs, see ``get_weather_scenario_runs``.
    prices : list[dict[str, pd.DataFrame]]
        Hourly prices per source of each row of ``runs``.
    output_dir : Path
        Output directory.
    scenario : str
        Scenario name.
    bench_colors : dict[str, str]
        Colors per source.
    """
    output_dir.mkdir(parents=True, exist_ok=True)
    runs = runs.assign(prices=prices)

    def plot(name: str, title: str, panels: dict[str, dict[str, pd.DataFrame]]) -> None:
        plot_price_duration_curves(
            panels=panels,
            fn=output_dir / f"price_duration_curves_EU27_{name}.pdf",
            title=f"Scenario {scenario} - {title}",
            bench_colors=bench_colors,
        )

    for horizon, df in runs.groupby("horizon"):
        columns = [
            f"Cluster {cluster} (WS {ws})"
            for cluster, ws in zip(df.cluster, df.weather_scenario)
        ]
        plot(str(horizon), f"Year {horizon}", dict(zip(columns, df.prices)))

    for cluster, df in runs.groupby("cluster"):
        columns = [
            f"Year {horizon} (WS {ws})"
            for horizon, ws in zip(df.horizon, df.weather_scenario)
        ]
        plot(f"cluster{cluster}", f"Cluster {cluster}", dict(zip(columns, df.prices)))

    pooled = {
        f"Year {horizon}": pool_prices(df.prices, df.weight)
        for horizon, df in runs.groupby("horizon")
    }
    plot("weighted", "WS weighted", pooled)


if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake(
            "plot_price_duration_curves",
            run="NT",
            configfiles="config/config.tyndp.yaml",
        )

    configure_logging(snakemake)
    set_scenario_config(snakemake)

    runs = get_weather_scenario_runs(
        snakemake.params.weather_scenarios, snakemake.params.planning_horizons
    )
    prices = [
        {
            MODEL_SOURCE: pd.read_csv(results, index_col=0),
            SOURCES_MAP["dashboard_out"]: pd.read_csv(dashboard, index_col=0),
        }
        for results, dashboard in zip(
            snakemake.input.results, snakemake.input.dashboard_data
        )
    ]

    plot_scenario(
        runs=runs,
        prices=prices,
        output_dir=Path(snakemake.output[0]),
        scenario=snakemake.params.scenario,
        bench_colors=snakemake.params.bench_colors,
    )

    logger.info("Price duration curves plotted successfully")
