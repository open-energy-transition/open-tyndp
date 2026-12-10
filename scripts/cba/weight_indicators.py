# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT
"""
Weights the CBA indicators of one project over the weather-scenario runs of a scenario for one planning horizon.

Every Open-TYNDP indicator is summed over the weather-scenario runs with the weights of the
representative weather scenarios, renormalized over the selection. A gap propagates: an
indicator with a NaN value in, or missing from, any weather scenario is NaN in the weighted
data. Whether the project is beneficial and its interpretation follow from the weighted B1
indicator. The TYNDP benchmark rows are the same in every weather scenario and are kept
once.

The weighted indicators have the columns of the indicators of a weather-scenario run, with
`wscenario` set to `weighted`.

Outputs
-------
- `results/{run}/cba/results/{horizon}/weighted/project_{cba_project}_{horizon}.csv`: weighted indicators in long format.
"""

import logging

import pandas as pd

from scripts._helpers import configure_logging, set_scenario_config
from scripts.cba.make_indicators import interpret_b1

logger = logging.getLogger(__name__)

RUN_COLUMNS = ["is_beneficial", "interpretation", "wscenario", "version"]


def weight_indicators(
    indicators: list[pd.DataFrame], weights: list[float]
) -> pd.DataFrame:
    """
    Combine the long-format CBA indicators of one project in several weather scenarios with weights.

    Parameters
    ----------
    indicators : list[pd.DataFrame]
        Indicators of the project per weather scenario, as written by `make_indicators`.
    weights : list[float]
        Weight of each weather scenario, summing to one.

    Returns
    -------
    pd.DataFrame
        Indicators with the weighted sum of the Open-TYNDP values, NaN for an indicator with
        a NaN value in or missing from any weather scenario, the benchmark rows of the first
        weather scenario and `wscenario` set to `weighted`.
    """
    columns = indicators[0].columns
    keys = columns.drop(["value", *RUN_COLUMNS]).tolist()
    values = pd.concat(
        [
            df.loc[df.source == "Open-TYNDP"].set_index(keys)["value"]
            for df in indicators
        ],
        axis=1,
        ignore_index=True,
    )
    weighted = values.dot(weights).rename("value").reset_index()
    b1 = weighted.set_index("indicator").loc["B1_total_system_cost_change"]
    is_beneficial, interpretation = interpret_b1(b1["value"], b1["method"].lower())
    weighted = weighted.assign(
        is_beneficial=is_beneficial, interpretation=interpretation
    )
    benchmark = indicators[0].loc[indicators[0].source != "Open-TYNDP"]
    return pd.concat([weighted, benchmark], ignore_index=True).assign(
        wscenario="weighted", version=indicators[0].version.iloc[0]
    )[columns]


if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake(
            "weight_indicators",
            run="NT",
            cba_project="t4",
            horizon="2030",
            configfiles="config/config.tyndp.yaml",
        )

    configure_logging(snakemake)
    set_scenario_config(snakemake)

    weights = snakemake.params.weights
    logger.info(f"Weighting {len(weights)} weather scenarios with {weights}")
    indicators = [pd.read_csv(fn) for fn in snakemake.input.indicators]
    weight_indicators(indicators, weights).to_csv(
        snakemake.output.indicators, index=False
    )
