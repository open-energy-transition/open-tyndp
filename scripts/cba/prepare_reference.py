# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT

"""
Prepare the CBA reference network of a planning horizon.

Applies the capacity adjustments from the SB reference grid to the CBA reference grid (see
`fix_reference_sb_to_cba`) to the `p_nom` of the links of the simplified SB network. Planning
horizons other than 2030 and 2040 use the adjustments of 2040.

**Inputs**

- `rules.simplify_sb_network.output.network`: Simplified SB network
- `resources/cba/reference_sb_to_cba_{horizon}.csv`: Capacity adjustments per directed link ID

**Outputs**

- `resources/cba/networks/reference_{horizon}.nc`: CBA reference network
"""

import logging

import pandas as pd
import pypsa

from scripts._helpers import configure_logging, set_scenario_config

logger = logging.getLogger(__name__)


def apply_reference_adjustments(
    n: pypsa.Network, adjustments_fn: str, horizon: str
) -> None:
    """
    Add the capacity adjustments to the `p_nom` of the links of the network, in place.

    Parameters
    ----------
    n : pypsa.Network
        Network to correct.
    adjustments_fn : str
        Path to the adjustments CSV produced by `fix_reference_sb_to_cba`.
    horizon : str
        Planning horizon, used for logging only.

    Raises
    ------
    ValueError
        If both buses of a corrected link exist but the link is missing, or if a corrected
        `p_nom` is negative. Links with a bus that is not in the network are skipped with a warning.
    """
    adjustments = pd.read_csv(adjustments_fn, index_col="link_id")["p_nom"]

    missing = adjustments.index.difference(n.links.index)
    unknown_bus = [
        link_id
        for link_id in missing
        if not set(link_id.removesuffix("-DC").split("-")) <= set(n.buses.index)
    ]
    absent = missing.difference(unknown_bus)
    if not absent.empty:
        raise ValueError(
            f"Reference grid adjustments for links missing from the network: {', '.join(absent)}"
        )
    if unknown_bus:
        logger.warning(
            f"Skipping reference grid adjustments for links with a bus not in the network: {', '.join(unknown_bus)}"
        )
    adjustments = adjustments.drop(missing)

    p_nom = n.links.loc[adjustments.index, "p_nom"] + adjustments
    negative = p_nom.index[p_nom < 0]
    if not negative.empty:
        raise ValueError(
            f"Reference grid adjustments lead to negative p_nom for links: {', '.join(negative)}"
        )

    logger.info(
        f"Reference grid adjustments for planning horizon {horizon} (MW):\n{adjustments.to_string()}"
    )
    n.links.loc[adjustments.index, "p_nom"] = p_nom


if __name__ == "__main__":
    if "snakemake" not in globals():
        from scripts._helpers import mock_snakemake

        snakemake = mock_snakemake(
            "prepare_reference",
            horizon="2030",
            run="NT",
            configfiles=["config/config.tyndp.yaml"],
        )

    configure_logging(snakemake)
    set_scenario_config(snakemake)

    n = pypsa.Network(snakemake.input.network)

    apply_reference_adjustments(
        n, snakemake.input.adjustments, snakemake.wildcards.horizon
    )

    n.export_to_netcdf(snakemake.output.network)
