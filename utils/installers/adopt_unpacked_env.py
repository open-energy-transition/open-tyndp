# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT
"""
Mark the PyPI packages of an environment unpacked by pixi-unpack as installed by pixi.

pixi-unpack records each wheel as installed by ``uv`` from a temporary file, so
``pixi run`` would download and reinstall them. Run with the python of the unpacked
environment; the records are rewritten as ``pixi install`` writes them: installer
``uv-pixi``, no ``direct_url.json`` for index packages and the locked URL for direct
URL dependencies.

Usage: <env>/python -I adopt_unpacked_env.py <pixi.lock>
"""

import json
import re
import sys
import sysconfig
from pathlib import Path, PurePosixPath
from urllib.parse import urlsplit


def wheel_name(url: str) -> str:
    return PurePosixPath(urlsplit(url).path).name


def adopt(site_packages: Path, lock: Path) -> None:
    locked = {
        wheel_name(url): url
        for url in re.findall(r"pypi: direct\+(\S+)", lock.read_text())
    }
    for installer in site_packages.glob("*.dist-info/INSTALLER"):
        if installer.read_text().strip() != "uv":
            continue
        record = installer.with_name("direct_url.json")
        wheel = wheel_name(json.loads(record.read_text())["url"])
        if wheel in locked:
            record.write_text(json.dumps({"url": locked[wheel], "archive_info": {}}))
        else:
            record.unlink()
        installer.write_text("uv-pixi")
        print(f"Adopted {installer.parent.name}")


if __name__ == "__main__":
    adopt(Path(sysconfig.get_paths()["purelib"]), Path(sys.argv[1]))
