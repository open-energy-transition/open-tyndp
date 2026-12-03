# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT

"""
Compute how much the CBA reference grid differs from the SB reference grid in a planning horizon.

The SB network is built from the TYNDP 2026 electricity reference grid (`Line-data.zip`). The CBA
uses its own reference grid (`cba_corrections/Line-data.zip`) with the manual corrections of
`data/cba/cba_reference_grid_corrections.csv`. For each link and direction, the adjustment is the
CBA total minus the SB total. Only links where the totals differ are written. `prepare_reference`
adds these adjustments to the SB network.

Today both files are identical and no correction changes a total, so there are no adjustments. The
step stays in place, so that a new CBA reference grid or a corrected total reaches the CBA network.

**Inputs**

- `rules.retrieve_tyndp_2026_cba_reference_grid.output.elec_reference_grid`: TYNDP 2026 CBA electricity reference grid from `cba_corrections/Line-data.zip`
- `rules.retrieve_tyndp_2026.output.elec_reference_grid`: TYNDP 2026 electricity reference grid used to build the SB network
- `data/cba/cba_reference_grid_corrections.csv`: Manual corrections of the CBA reference grid

**Outputs**

- `resources/cba/reference_sb_to_cba_{horizon}.csv`: Capacity adjustments (`p_nom`, MW) per link ID (`{bus0}-{bus1}-DC`, one per direction)
"""

import logging

from scripts._helpers import configure_logging, set_scenario_config
from scripts.cba._helpers import read_reference_grid

logger = logging.getLogger(__name__)

if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake(
            "fix_reference_sb_to_cba",
            horizon="2040",
            run="NT",
            configfiles=["config/config.tyndp.yaml"],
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

    adjustments = total_cba.sub(total_sb, fill_value=0).rename("p_nom")
    adjustments = adjustments[adjustments.ne(0)]

    if adjustments.empty:
        logger.info(f"CBA and SB reference grids are identical for {horizon}.")
    else:
        logger.info(
            f"CBA and SB reference grids differ on {len(adjustments)} links for {horizon} (MW):\n{adjustments.to_string()}"
        )
    adjustments.to_csv(snakemake.output.adjustments)
