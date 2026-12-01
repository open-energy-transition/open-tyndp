# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT

"""
Compute the capacity adjustments from the SB network to the CBA reference grid of a planning horizon.

The SB network is built from the TYNDP 2026 electricity reference grid (`Line-data.zip`).
The CBA reference grid (`cba_corrections/Line-data.zip`) is the only truth for the CBA. At present,
both files are identical, so the adjustments are empty. The script keeps the check in place, so a
future update of the CBA reference grid reaches the CBA reference network.

The adjustment per directed link is the difference of the reference grid `total` between the CBA
and the SB grid. Only links with a non-zero difference are written.

**Inputs**

- `rules.retrieve_tyndp_2026_cba_reference_grid.output.elec_reference_grid`: TYNDP 2026 CBA electricity reference grid from `cba_corrections/Line-data.zip`
- `rules.retrieve_tyndp_2026.output.elec_reference_grid`: TYNDP 2026 electricity reference grid used to build the SB network

**Outputs**

- `resources/cba/reference_sb_to_cba_{horizon}.csv`: Capacity adjustments (`p_nom`, MW) per directed link ID (`{bus0}-{bus1}-DC`)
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
    total_cba = read_reference_grid(snakemake.input.elec_reference_grid_cba, horizon)[
        "total"
    ]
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
