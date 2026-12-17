<!--
SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
SPDX-License-Identifier: CC-BY-4.0
-->

# Installers for Open-TYNDP

Windows (NSIS) and Linux (makeself) installers that set up Open-TYNDP and the
[Open-TYNDP app](https://github.com/open-energy-transition/open-tyndp-app) (beta) without a terminal.
The user guide is in [doc/installation.md](../../doc/installation.md).

**Table of Contents:**
- [Overview](#overview) - What the installers do
- [Building](#building) - Build the installers locally
- [Release order](#release-order) - How installers, results and offline variants are published
- [Silent and non-interactive installs](#silent-and-non-interactive-installs) - For CI and administrators
- [Troubleshooting](#troubleshooting) - Common issues and solutions

---

## Overview

**File structure:**
```
utils/installers/
├── build_installer.sh        # builds open-tyndp-<version>-Windows-x86_64.exe or -Linux-x86_64.run
├── build_offline.sh          # bundles an installer with the environment pack (offline variant)
├── adopt_unpacked_env.py     # makes an environment unpacked by pixi-unpack usable with `pixi run`
├── check_installed_app.py    # starts the installed app, checks it and stops it (CI)
├── windows/
│   ├── installer.nsi
│   ├── oet_logo.bmp
│   └── oet_logo.ico
└── linux/
    ├── setup.sh              # startup script of the .run file
    └── oet_logo.png
```

Both installers bundle the pixi executable and a shallow clone of the repository. They

1. extract the repository to a folder chosen by the user (default `open-tyndp-<version>` in the home folder, or
   `C:\open-tyndp-<version>` on Windows if the home folder path has spaces; no spaces allowed). A folder that already
   holds Open-TYNDP is only reused if it is at the same release (its `pixi.toml` has `version = "v<version>"`),
   otherwise the installer asks for another folder, so an upgrade never runs on an old checkout,
2. install the `open-tyndp` pixi environment, which includes the app (`app` feature in `pixi.toml`),
3. add the release results with `open-tyndp-app-get-results` (optional, ticked by default; skipped if the
   environment was not installed),
4. create an **Open-TYNDP** shortcut that runs
   `pixi run -e open-tyndp open-tyndp-app --open-tyndp-root <repo> --pixi <pixi> --open-browser`
   and an **Open-TYNDP terminal (advanced)** shortcut with the environment activated.

| | Windows | Linux |
|---|---|---|
| pixi | `%LOCALAPPDATA%\open-tyndp\pixi.exe` | `~/.local/share/open-tyndp/pixi` |
| Shortcuts | Start Menu folder `Open-TYNDP`, desktop `Open-TYNDP` | `~/.local/share/applications/open-tyndp*.desktop` |
| App window | console window; closing it stops the app, on errors it stays open | terminal window; closing it stops the app, on errors it stays open |
| Uninstall | Add/Remove Programs or Start Menu | `~/.local/share/open-tyndp/uninstall.sh [--remove-repo]` |

### Release results

The results step uses `results-v<version>.zip` next to the installer if it exists, else
`https://storage.googleapis.com/open-tyndp-data-store/outcomes/<version>/results-v<version>.zip`.
If the archive is not published yet or cannot be added, the installer says so and continues.
The archive must follow the app's layout (`results/<run>/...`, optionally `resources/<run>/...`, nothing else at the
top level); build it with `utils/package_release_results.py`. Archives up to v0.10 have the run folder's content at
the top level and are refused.

### Offline variant

`build_offline.sh` packs the locked `open-tyndp` environment with [pixi-pack](https://github.com/Quantco/pixi-pack)
(including the app's PyPI wheel) into `open-tyndp-env.tar` and bundles it with the installer and `pixi-unpack`:

- Windows: `open-tyndp-<version>-Windows-x86_64-offline.zip`
- Linux: `open-tyndp-<version>-Linux-x86_64-offline.tar`

Users must extract the archive and run the installer from the extracted folder. On Windows, double-clicking the
installer inside the zip runs it from a temporary folder without the other files, and it falls back to downloading.
The installer logs whether it uses the files next to it or downloads.

If `open-tyndp-env.tar` is next to the installer, the installer unpacks it into `<repo>/.pixi/envs/open-tyndp` with
`pixi-unpack` and runs `adopt_unpacked_env.py`, which rewrites the PyPI install records the way `pixi install`
writes them. `pixi run -e open-tyndp` then finds the environment up to date and needs no network.
The release results (several GB) exceed GitHub's 2 GiB limit per release asset and are not bundled; users put
`results-v<version>.zip` from Zenodo next to the installer.

---

## Building

```bash
utils/installers/build_installer.sh windows   # open-tyndp-<version>-Windows-x86_64.exe (~120 MB)
utils/installers/build_installer.sh linux     # open-tyndp-<version>-Linux-x86_64.run (~120 MB)
VERSION=<version> utils/installers/build_offline.sh windows|linux
```

The scripts run on Linux and need pixi (NSIS, makeself and pixi-pack come via `pixi exec`). `VERSION` defaults to
`git describe`. The repository bundle is cloned from `HEAD`, so commit changes before building.

The `Installers` workflow (`.github/workflows/installers.yaml`) builds both installers on every published release,
signs the Windows installer, runs a smoke test of each installer (silent install, start the app, Quit app) and
attaches the installers to the release once both smoke tests pass. Run manually with `offline: true`, it instead
bundles the installers already attached to the release into the offline variants, smoke-tests them with downloads
blocked and attaches only the offline variants. Comment `/build-installer` on a pull request to build them from the PR.

---

## Release order

The release results are computed from the release tag, so they exist only after the release:

1. Tag and publish the release `v<version>`. The `Installers` workflow attaches the online installers
   (`.exe`, `.run`), built without results.
2. Run the release scenarios from the tag.
3. Package the results with `pixi run -e open-tyndp python utils/package_release_results.py <version> <run> [<run> ...]`, upload
   `results-v<version>.zip` to the fixed URL above and to the `open_tyndp_prelim` Zenodo record, and add the
   version to `data/tyndp_versions.csv`. From now on the online installers add the results.
   `retrieve_presolved_networks` reads the pre-solved networks for the CBA from this archive and stops with an error
   unless it holds exactly one `networks/solved_<year>.nc` per planning horizon, so package one run per horizon.
4. Run the `Installers` workflow manually with `release_tag: v<version>` and `offline: true` to attach the offline
   variants to the same release.

---

## Silent and non-interactive installs

Windows:

```
open-tyndp-<version>-Windows-x86_64.exe /S [/REPO=C:\path\to\open-tyndp] [/NOENV] [/NORESULTS] [/D=<pixi folder>]
```

Linux (options after `--` go to the installer):

```
bash open-tyndp-<version>-Linux-x86_64.run -- --yes [--dir ~/open-tyndp-<version>] [--no-env] [--no-results]
```

---

## Troubleshooting

**Installation fails during `pixi install`:**
- Check internet connection, or use the offline variant
- Temporarily disable antivirus
- Ensure enough disk space (~5 GB free, plus the release results)

**Path contains spaces error:**
- Choose a path without spaces (e.g., `C:\Users\YourName\open-tyndp` not `C:\Program Files\open-tyndp`)
- Snakemake requires paths without spaces

**The release results were not added:**
- They are published some days after the release, and need the environment. The installer prints the command to add
  them later.

**"The folder holds another version of Open-TYNDP":**
- Choose a new folder for this release; your old folder and its results stay as they are.

**Linux: the `.run` file fails with "Permission denied" or cannot execute in `/tmp`:**
- `/tmp` may be mounted `noexec`. Extract elsewhere: `mkdir -p ~/tmp && TMPDIR=~/tmp bash open-tyndp-<version>-Linux-x86_64.run`

### Debugging Installation Issues

On Windows, right-click the details pane of the installer and choose **Copy Details To Clipboard**, then paste the
log into an issue. On Linux, the installer prints everything to the terminal.

## References

- [NSIS Documentation](https://nsis.sourceforge.io/Docs/), [Modern UI](https://nsis.sourceforge.io/Docs/Modern%20UI%202/Readme.html)
- [makeself](https://makeself.io/)
- [pixi-pack](https://github.com/Quantco/pixi-pack)
- [Conda Constructor NSIS Template](https://github.com/conda/constructor/blob/main/constructor/nsis/main.nsi.tmpl)
- Project issues: https://github.com/open-energy-transition/open-tyndp/issues
