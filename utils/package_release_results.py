# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT
"""
Package the results of release runs into ``results-v<version>.zip``.

The archive holds ``results/<run>/`` of each run and, if present, the run's
``resources/<run>/bidding_zones.geojson`` and input networks
``resources/<run>/networks/composed_<year>.nc``. This is the layout the
Open-TYNDP app and the installers unpack into an Open-TYNDP folder.
``retrieve_presolved_networks`` reads the pre-solved networks for the CBA from
the archive of the dataset ``open_tyndp_prelim`` and requires exactly one
``networks/solved_<year>.nc`` per planning horizon, i.e. one run per horizon.

Usage: python utils/package_release_results.py <version> <run> [<run> ...]
"""

import argparse
import zipfile
from collections.abc import Iterator
from pathlib import Path

SKIPPED = {"app_cache", ".DS_Store", "__MACOSX"}


def run_files(run: str) -> Iterator[Path]:
    results = Path("results") / run
    if not (results / "networks").is_dir():
        raise FileNotFoundError(f"{results}/networks does not exist.")
    for path in sorted(results.rglob("*")):
        if path.is_file() and not SKIPPED & set(path.parts):
            yield path
    zones = Path("resources") / run / "bidding_zones.geojson"
    if zones.is_file():
        yield zones
    yield from sorted(zones.parent.glob("networks/composed_*.nc"))


def package(version: str, runs: list[str]) -> Path:
    archive = Path(f"results-v{version}.zip")
    with zipfile.ZipFile(archive, "x") as zf:
        for run in runs:
            for path in run_files(run):
                stored = path.suffix == ".nc"
                zf.write(
                    path,
                    path.as_posix(),
                    zipfile.ZIP_STORED if stored else zipfile.ZIP_DEFLATED,
                )
    return archive


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("version", help="release version without 'v', e.g. 0.11")
    parser.add_argument("runs", nargs="+", help="run names as in results/<run>")
    args = parser.parse_args()
    archive = package(args.version, args.runs)
    print(f"Created {archive} ({archive.stat().st_size // 2**20} MB)")
