# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT

"""
Collect the adjustments from the SB network to the CBA reference network of a planning horizon.

The SB network is built from the TYNDP 2026 electricity reference grid (`Line-data.zip`). The CBA
uses its own reference grid (`cba_corrections/Line-data.zip`) with the manual corrections of
`data/cba/cba_reference_grid_corrections.csv`. For each link and direction, the grid adjustment
adds the CBA total minus the SB total to `p_nom`. Only links where the totals differ are written.

Where the CBA market model has outputs for the run (NT scenario, planning horizons 2035, 2040 and
2050, see `cba.market_model_corrections`), the applied corrections of `build_sb_to_cba_corrections`
(installed capacities, electricity demand, capacity factors and hydro inflows) are appended.
`prepare_reference` applies all adjustments to the simplified SB network.

**Inputs**

- `rules.retrieve_tyndp_2026_cba.output.elec_reference_grid`: TYNDP 2026 CBA electricity reference grid from `cba_corrections/Line-data.zip`
- `rules.retrieve_tyndp_2026.output.elec_reference_grid`: TYNDP 2026 electricity reference grid used to build the SB network
- `data/cba/cba_reference_grid_corrections.csv`: Manual corrections of the CBA reference grid
- `resources/cba/sb_to_cba_corrections_{horizon}.xlsx` (optional): Market model corrections, sheet `adjustments`

**Outputs**

- `resources/cba/reference_sb_to_cba_{horizon}.csv`: Adjustments with the columns `component`,
  `name`, `attribute`, `operation` (`add`, `scale`, `set` or `add_component`), `value` and `topic`. Grid
  adjustments add to the `p_nom` (MW) of the links `{bus0}-{bus1}-DC`, one per direction.
"""

import logging

import pandas as pd

from scripts._helpers import configure_logging, set_scenario_config
from scripts.cba._helpers import read_reference_grid

logger = logging.getLogger(__name__)

ADJUSTMENT_COLUMNS = ["component", "name", "attribute", "operation", "value", "topic"]


def grid_adjustments(total_cba: pd.Series, total_sb: pd.Series) -> pd.DataFrame:
    """
    Return the `p_nom` adjustments from the SB to the CBA reference grid.

    Parameters
    ----------
    total_cba, total_sb : pd.Series
        Total capacity of the year per link ID (`{bus0}-{bus1}-DC`) in the CBA and the SB
        reference grid.

    Returns
    -------
    pd.DataFrame
        One `add` adjustment of the link `p_nom` (MW) per link whose totals differ.
    """
    difference = total_cba.sub(total_sb, fill_value=0)
    difference = difference[difference.ne(0)]
    return pd.DataFrame(
        {
            "component": "Link",
            "name": difference.index,
            "attribute": "p_nom",
            "operation": "add",
            "value": difference.values,
            "topic": "reference grid",
        }
    )


if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake(
            "fix_reference_sb_to_cba",
            run="NT/2040/ws065",
            configfiles=["config/config.tyndp.yaml"],
            horizon="2040",
        )

    configure_logging(snakemake)
    set_scenario_config(snakemake)

    horizon = int(snakemake.wildcards.horizon)
    total_cba = read_reference_grid(
        snakemake.input.elec_reference_grid_cba,
        horizon,
        snakemake.input.cba_reference_grid_corrections,
    )["total"]
    total_sb = read_reference_grid(snakemake.input.elec_reference_grid_sb, horizon)[
        "total"
    ]
    adjustments = [grid_adjustments(total_cba, total_sb)]
    if snakemake.input.sb_to_cba_corrections:
        corrections = pd.read_excel(
            snakemake.input.sb_to_cba_corrections, sheet_name="adjustments"
        )
        adjustments.append(corrections[ADJUSTMENT_COLUMNS])
    adjustments = pd.concat(adjustments, ignore_index=True)

    per_topic = adjustments.groupby("topic").size()
    logger.info(f"Adjustments for {horizon} per topic:\n{per_topic.to_string()}")
    adjustments.to_csv(snakemake.output.adjustments, index=False)
