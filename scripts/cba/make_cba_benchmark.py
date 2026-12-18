# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT
"""
Computes accuracy indicators comparing the CBA indicators of Open-TYNDP against the TYNDP CBA reference results.

The accuracy indicators follow Wen et al. (2022), as for the Scenario Building benchmark in
`make_benchmark`. They are computed per project type and CBA indicator over all projects, for
each planning horizon and for all planning horizons together. Only CBA indicators available in both
sources for a project type are compared. A project without a value in one of the sources for at
least one of the planning horizons is counted as missing. For a collection scenario, the Open-TYNDP
indicators are the ones weighted over its climate years.

Outputs
-------
- `results/{run}/cba/validation/kpis_all_years.csv`: accuracy indicators per planning horizon, project type and CBA indicator.
- `results/{run}/cba/validation/project_values_all_years.csv`: compared values of both sources per project type, CBA indicator, project and planning horizon.
"""

import logging
from pathlib import Path

import pandas as pd

from scripts._helpers import configure_logging, set_scenario_config
from scripts.cba._helpers import (
    CENTRAL_SUBINDICES,
    REFERENCE_HORIZONS,
    REFERENCE_SOURCE,
    select_weighted_cyear,
)
from scripts.sb._helpers import MODEL_SOURCE, get_version
from scripts.sb.make_benchmark import (
    EPS,
    _compute_missing,
    _compute_smape,
    _compute_smdape,
    _compute_smpe,
)

logger = logging.getLogger(__name__)

ALL_HORIZONS = "all"


def load_indicators(indicators_fn: list[str]) -> pd.DataFrame:
    """
    Load the CBA indicators of the planning horizons with reference values.

    Parameters
    ----------
    indicators_fn : list[str]
        Paths to the combined indicators, one per planning horizon, or for a collection scenario
        to the ensemble indicators, one per project and planning horizon. The file of a planning
        horizon without assessed projects is empty.

    Returns
    -------
    pd.DataFrame
        Indicators of both sources in long format, empty if no project is assessed.
    """
    indicators = []
    for fn in indicators_fn:
        if Path(fn).stat().st_size == 0:
            logger.warning(f"No CBA indicators in {fn}, skipping.")
            continue
        indicators.append(pd.read_csv(fn))
    if not indicators:
        return pd.DataFrame()
    df = select_weighted_cyear(pd.concat(indicators, ignore_index=True))
    return df[df.planning_horizon.isin(REFERENCE_HORIZONS)]


def pair_sources(df: pd.DataFrame) -> pd.DataFrame:
    """
    Pair the Open-TYNDP and reference values per project and planning horizon.

    Parameters
    ----------
    df : pd.DataFrame
        Indicators of both sources in long format.

    Returns
    -------
    pd.DataFrame
        Values with one column per source, for the indicators available in both sources.
    """
    central = df[df.subindex.fillna("").isin(CENTRAL_SUBINDICES)]
    project_values = central.pivot(
        index=["project_type", "indicator", "project_code", "planning_horizon"],
        columns="source",
        values="value",
    ).reindex(columns=[MODEL_SOURCE, REFERENCE_SOURCE])
    available = (
        project_values.notna()
        .groupby(["project_type", "indicator"])
        .transform("any")
        .all(axis=1)
    )
    lacking = (
        ~project_values[~available].notna().groupby(["project_type", "indicator"]).any()
    )
    lacking = lacking.stack()[lambda s: s].reset_index()
    n_types = project_values.index.unique("project_type").size
    for source, df_source in lacking.groupby("source"):
        types = df_source.groupby("indicator").project_type.agg(list)
        names = [
            i if len(t) == n_types else f"{i} ({', '.join(t)})"
            for i, t in types.items()
        ]
        logger.info(
            f"Skipping indicators without values in {source}: {', '.join(names)}."
        )
    return project_values[available]


def compute_accuracy(
    project_values: pd.DataFrame, eps: float = EPS, precision: int = 2
) -> pd.DataFrame:
    """
    Compute the accuracy indicators per planning horizon, project type and CBA indicator.

    Parameters
    ----------
    project_values : pd.DataFrame
        Values with one column per source, as returned by `pair_sources`.
    eps : float, default EPS
        Small value used when the denominator is zero.
    precision : int, default 2
        Number of decimal places to round to.

    Returns
    -------
    pd.DataFrame
        Accuracy indicators, number of pairs and number of missing projects, for each planning
        horizon and for all planning horizons together.
    """
    keys = ["planning_horizon", "project_type", "indicator"]
    per_horizon = project_values.rename(index=str, level="planning_horizon")
    all_horizons = project_values.rename(
        index=lambda _: ALL_HORIZONS, level="planning_horizon"
    )
    accuracy = {}
    for group, df_group in pd.concat([per_horizon, all_horizons]).groupby(keys):
        mask = df_group.isna().any(axis=1)
        df = df_group[~mask]
        accuracy[group] = {
            "sMPE": _compute_smpe(df, MODEL_SOURCE, REFERENCE_SOURCE, eps),
            "sMAPE": _compute_smape(df, MODEL_SOURCE, REFERENCE_SOURCE, eps),
            "sMdAPE": _compute_smdape(df, MODEL_SOURCE, REFERENCE_SOURCE, eps),
            "Pairs": len(df),
            "Missing projects": _compute_missing(df_group[mask], "project_code"),
        }
    return (
        pd.DataFrame.from_dict(accuracy, orient="index")
        .rename_axis(keys)
        .round(precision)
    )


if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake(
            "make_cba_benchmark",
            run="NT",
            configfiles=["config/config.tyndp.yaml"],
        )

    configure_logging(snakemake)
    set_scenario_config(snakemake)

    indicators = load_indicators(snakemake.input.indicators)
    project_values = pd.DataFrame() if indicators.empty else pair_sources(indicators)

    if project_values.empty:
        logger.warning(f"No CBA indicators to compare against {REFERENCE_SOURCE}.")
        pd.DataFrame().to_csv(snakemake.output.kpis)
        pd.DataFrame().to_csv(snakemake.output.project_values)
    else:
        version = get_version()
        compute_accuracy(project_values).assign(
            reference=REFERENCE_SOURCE, version=version
        ).to_csv(snakemake.output.kpis)
        units = indicators.groupby("indicator").units.first()
        project_values.assign(
            units=project_values.index.get_level_values("indicator").map(units),
            version=version,
        ).to_csv(snakemake.output.project_values)
