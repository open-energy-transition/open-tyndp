# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT
"""
Smoke test of an installed Open-TYNDP: start the app as the installer's shortcut does,
check its API and frontend, then stop it with "Quit app".

Usage: python check_installed_app.py --open-tyndp-root <repo> --pixi <pixi executable>
"""

import argparse
import json
import subprocess
import time
import urllib.error
import urllib.request
from pathlib import Path

START_TIMEOUT = 900
EXIT_TIMEOUT = 120


def get(url: str) -> str:
    with urllib.request.urlopen(url, timeout=60) as response:
        return response.read().decode()


def wait_for_health(base: str, root: Path, app: subprocess.Popen[bytes]) -> None:
    deadline = time.monotonic() + START_TIMEOUT
    while time.monotonic() < deadline:
        if app.poll() is not None:
            raise RuntimeError(f"The app exited with code {app.returncode} on start.")
        try:
            health = json.loads(get(f"{base}/api/health"))
        except (urllib.error.URLError, ConnectionError):
            time.sleep(2)
            continue
        if Path(health["open_tyndp_root"]) != root:
            raise RuntimeError(
                f"The app serves {health['open_tyndp_root']}, not {root}."
            )
        return
    raise RuntimeError(f"The app did not answer within {START_TIMEOUT} s.")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--open-tyndp-root", type=Path, required=True)
    parser.add_argument("--pixi", type=Path, required=True)
    parser.add_argument("--port", type=int, default=8765)
    args = parser.parse_args()
    root, pixi = args.open_tyndp_root.resolve(), args.pixi.resolve()
    base = f"http://127.0.0.1:{args.port}"
    command = [
        str(pixi),
        "run",
        "--manifest-path",
        str(root / "pixi.toml"),
        "-e",
        "open-tyndp",
        "open-tyndp-app",
        "--open-tyndp-root",
        str(root),
        "--pixi",
        str(pixi),
        "--port",
        str(args.port),
    ]
    app = subprocess.Popen(command, cwd=root)
    try:
        wait_for_health(base, root, app)
        if '<div id="root">' not in get(f"{base}/"):
            raise RuntimeError("GET / did not return the app's HTML.")
        print(f"The app answers at {base}", flush=True)
        request = urllib.request.Request(f"{base}/api/shutdown", method="POST")
        urllib.request.urlopen(request, timeout=60).close()
        if app.wait(timeout=EXIT_TIMEOUT) != 0:
            raise RuntimeError(f"The app exited with code {app.returncode}.")
        print("The app stopped after Quit app", flush=True)
    finally:
        if app.poll() is None:
            app.kill()


if __name__ == "__main__":
    main()
