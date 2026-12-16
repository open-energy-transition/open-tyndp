<!-- SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp> -->
<!-- SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur> -->
<!-- SPDX-License-Identifier: CC-BY-4.0 -->

# Installation {#installation}

The subsequently described installation steps are demonstrated as shell commands, where the `$` sign denotes the
shell prompt.


## Option A: Installers for Windows and Linux (Recommended) {#installers}

The installers set up Open-TYNDP without using a terminal. They also set up the
[Open-TYNDP app](https://github.com/open-energy-transition/open-tyndp-app), which lets you explore
results, change assumptions and start runs in your web browser.

!!! warning "Beta test version"
    The Open-TYNDP app is a beta test version. Expect missing features, changing layouts and bugs, and
    check figures against the Open-TYNDP outputs before you use them. Please report problems in the
    [app's issue tracker](https://github.com/open-energy-transition/open-tyndp-app/issues).

### Windows {#windows_installer}

1. Download `open-tyndp-<version>-Windows-x86_64.exe` from the [latest release](https://github.com/open-energy-transition/open-tyndp/releases/latest).
2. Double-click it. No administrator rights are needed.
3. Keep the suggested folder (it must not contain spaces) and the ticked boxes, and click **Install**. Downloading
   the environment takes 5-15 minutes; the release results are several GB more. Each release gets its own folder,
   `open-tyndp-<version>`; an older Open-TYNDP folder and its results stay as they are.
4. Click **Finish** with "Start Open-TYNDP now" ticked, or later double-click the **Open-TYNDP** shortcut on your
   desktop or in the Start Menu.

The app opens in your web browser; the first start can take a minute, or 5-15 minutes if you did not install the
environment during the installation. A console window runs the app; keep it open while you use the app. Stop the app
with **Quit app** in its menu bar or by closing that window. If the app stops with an error, the window stays open
and shows it.

The Start Menu also has **Open-TYNDP terminal (advanced)**, a PowerShell with the `open-tyndp` environment activated
in the repository folder, for running Snakemake yourself.

### Linux {#linux_installer}

1. Download `open-tyndp-<version>-Linux-x86_64.run` from the [latest release](https://github.com/open-energy-transition/open-tyndp/releases/latest).
2. Open a terminal in the download folder and run:

    ```console
    $ bash open-tyndp-<version>-Linux-x86_64.run
    ```

3. Confirm the suggested folder (`~/open-tyndp-<version>`, it must not contain spaces) and whether to add the release results.

Afterwards, start **Open-TYNDP** from your applications menu. **Open-TYNDP terminal (advanced)** opens a shell with
the environment activated. To uninstall, run `~/.local/share/open-tyndp/uninstall.sh` (add `--remove-repo` to also
delete the Open-TYNDP folder with all your work).

### Offline variant {#offline_installer}

For networks that block conda-forge, a release can also offer `open-tyndp-<version>-Windows-x86_64-offline.zip`
and `open-tyndp-<version>-Linux-x86_64-offline.tar`. They hold the installer, the packed environment
(`open-tyndp-env.tar`) and `pixi-unpack`. Extract the archive first (on Windows: right-click, **Extract All**) and run the installer from the extracted
folder: it uses the files next to it instead of downloading the environment.

The release results are too large for a release asset. Download `results-v<version>.zip` from the
[Zenodo record of the release](https://doi.org/10.5281/zenodo.18608105) and put it into the same folder before you
run the installer.

### Adding the release results later

If the release results were not added during the installation, for example because they were not published yet,
add them from the advanced terminal:

```console
$ open-tyndp-app-get-results https://storage.googleapis.com/open-tyndp-data-store/outcomes/<version>/results-v<version>.zip --open-tyndp-root .
```

For more details about the installers, see `utils/installers/README.md` in the repository.

!!! note
    If you prefer manual installation or need more control over the setup process, follow the instructions below for cloning the repository and installing dependencies manually.


## Option B: Manual installation (All Platforms) {#manual_installation}

### Clone the Repository {#clone_repo}

First of all, clone the [Open-TYNDP repository](https://github.com/open-energy-transition/open-tyndp) using the version control system `git` in the command line.

```console
$ git clone https://github.com/open-energy-transition/open-tyndp.git
```

The `master` branch is under active development. Unless you want to contribute,
check out the latest [release](https://github.com/open-energy-transition/open-tyndp/releases), for example:

```console
$ cd open-tyndp
$ git checkout v0.10
```

The last release for the TYNDP 2024 cycle was `v0.9.2`. Its code is kept on the `tyndp-2024` branch, which only receives critical fixes.

## Install Python Dependencies {#deps}

### Preferred method: `pixi`

PyPSA-Eur, and consequently Open-TYNDP, relies on a set of other Python packages to function.
We manage these using [pixi](https://pixi.sh/latest/).
Once pixi is installed, you can activate the project environment for your operating system and have access to all the PyPSA-Eur dependencies from the command line:

```console
$ pixi shell -e open-tyndp
```

!!! tip
    You can also set up automatic shell activation in several popular editors (e.g. in [VSCode](https://pixi.sh/dev/integration/editor/vscode/) or [Zed](https://pixi.sh/dev/integration/editor/zed/)).
    Refer to the `pixi` documentation for the most up-to-date options.

!!! note
    We don't currently support linux operating systems using ARM processors since certain packages, such as `PySCIPOpt`, require being built from source.

### Legacy method: `conda`

If you cannot access `pixi` on your machine, you can also install using [conda](https://docs.conda.io/projects/conda/en/stable/user-guide/install/index.html) (or `mamba`/`micromamba`).
To do so, we highly recommend you install from one of our platform-specific environment files:

* For Intel/AMD processors:
    - Linux: `envs/open-tyndp_linux-64.pin.txt`
    - macOS: `envs/open-tyndp_osx-64.pin.txt`
    - Windows: `envs/open-tyndp_win-64.pin.txt`

* For ARM processors:
    - macOS (Apple Silicon): `envs/open-tyndp_osx-arm64.pin.txt`
    - Linux (ARM): Currently not supported via lock files; requires building certain packages, such as `PySCIPOpt`, from source

```console
$ conda update conda

$ conda create -n open-tyndp --file envs/open-tyndp_linux-64.pin.txt # select the appropriate file for your platform

$ conda activate open-tyndp
```

These platform-specific files have locked dependencies, to ensure reproducibility.
If you are having difficulties with the above files, you can also install directly from the un-locked environment YAML file (not recommended):

```console
$ conda update conda

$ conda env create -n open-tyndp -f envs/environment.yaml

$ conda activate open-tyndp
```

## Install a Solver

PyPSA passes the PyPSA-Eur network model to an external solver for performing the optimisation.
PyPSA is known to work with the free software

- [HiGHS](https://highs.dev/)
- [Cbc](https://github.com/coin-or/Cbc)
- [GLPK](https://www.gnu.org/software/glpk/) ([WinGLKP](http://winglpk.sourceforge.net/))
- [SCIP](https://pyscipopt.readthedocs.io/)

and the non-free, commercial software (for some of which free academic licenses are available)

- [Gurobi](https://www.gurobi.com/documentation/quickstart.html)
- [CPLEX](https://www.ibm.com/products/ilog-cplex-optimization-studio)
- [FICO Xpress Solver](https://www.fico.com/de/products/fico-xpress-solver)
- [Mosek](https://www.mosek.com/)

For installation instructions of these solvers for your operating system, follow the links above.
Commercial solvers such as Gurobi and CPLEX currently significantly outperform open-source solvers for large-scale problems, and
it might be the case that you can only retrieve solutions by using a commercial solver.
Nevertheless, you can still use open-source solvers for smaller problems.

!!! note "See also"
    [Instructions how to install a solver in the documentation of PyPSA](https://docs.pypsa.org/latest/home/installation/#solvers)

!!! note
    The rules [cluster_network][] solves a mixed-integer quadratic optimisation problem for clustering.
    The open-source solvers HiGHS, Cbc and GlPK cannot handle this. A fallback to SCIP is implemented in this case, which is included in the standard environment specifications.
    The `pixi` environment already includes HiGHS, SCIP and the Gurobi Python package.
    To use Gurobi, you additionally need to set up your [Gurobi license](https://www.gurobi.com/solutions/licensing/).

    To use Xpress, install the `xpress` Python package and ensure you have:

    - `XPRESSDIR` environment variable pointing to your Xpress installation
    - `XPAUTH_PATH` environment variable pointing to your license directory
    - A valid Xpress license file

    Then configure the solver in your config file:

    ```yaml
    solving:
      solver:
        name: xpress
        options: xpress-default
    ```

    For GPU-accelerated solving, use:

    ```yaml
    solving:
      solver:
        name: xpress
        options: xpress-gpu
    ```
