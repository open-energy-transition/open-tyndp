# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT

import copy
from collections.abc import Callable
from functools import partial, lru_cache

import os, sys, glob
import requests

import pandas as pd
import json
import yaml

path = workflow.source_path("../scripts/_helpers.py")
sys.path.insert(0, os.path.dirname(path))

from scripts._helpers import (
    load_data_versions,
    select_weather_scenarios,
    weather_scenario_run,
    weather_scenario_weights,
)
from snakemake.iocontainers import Wildcards
from snakemake.utils import update_config


def navigate_config(config, keys, default=None):
    """Retrieve a nested value from a dictionary using a tuple of keys."""
    value = config
    for key in keys:
        if isinstance(value, list):
            value = value[key]
        else:
            value = value.get(key, default)
        if value == default:
            return default
    return value


def merge_configs(base_config, scenario_config):
    """Merge base config with a specific scenario without modifying the original."""
    merged = copy.deepcopy(base_config)
    update_config(merged, scenario_config)
    return merged


@lru_cache
def scenario_config(scenario_name):
    """Retrieve a scenario config based on the overrides from the scenario file."""
    return merge_configs(config, scenarios[scenario_name])


def parent_run(run: str) -> str:
    """Return the parent run that builds the weather-independent resources of `run`."""
    return run_parents.get(run, run)


def parent_path(path: str, w: Wildcards) -> str:
    """Return `path` with its first `{run}` resolved to the parent of the `run` wildcard."""
    return path.replace("{run}", parent_run(w.get("run", "")), 1)


def from_parent(path: str) -> Callable:
    """Return an input function resolving the first `{run}` of `path` to the parent run."""
    return partial(parent_path, path)


def is_parent(run: str) -> bool:
    """Return whether `run` is a scenario split into weather-scenario runs."""
    return run in run_parents.values()


def child_runs(run: str | None) -> list[str]:
    """Return the weather-scenario child runs of `run`."""
    return [child for child, parent in run_parents.items() if parent == run]


def horizon_weights(w: Wildcards) -> pd.Series:
    """Return the renormalized weights of the selected weather scenarios for the `horizon` wildcard."""
    return weather_scenario_weights(
        config_provider("representative_weather_scenarios_tyndp")(w), int(w.horizon)
    )


def horizon_runs(w: Wildcards) -> list[str]:
    """Return the weather-scenario runs of the parent `run` for the `horizon` wildcard, in the order of `horizon_weights`."""
    return [
        weather_scenario_run(w.run, int(w.horizon), ws)
        for ws in horizon_weights(w).index
    ]


def weather_scenario(w: Wildcards) -> int:
    """Return the single TYNDP 2026 weather scenario (climate year column index) of the run, also for data of an earlier available year."""
    horizons = config_provider("planning_horizons")(w)
    selected = select_weather_scenarios(
        config_provider("representative_weather_scenarios_tyndp")(w), horizons
    ).weather_scenario.tolist()
    if len(selected) != 1:
        raise ValueError(
            f"The run with planning horizons {horizons} selects the weather scenarios "
            f"{selected}, but its weather-dependent jobs need exactly one."
        )
    return selected[0]


@lru_cache(maxsize=128)
def _get_config_cached(wildcards_tuple):
    """
    Get full scenario-aware config for given wildcards (internal cached version).

    Parameters
    ----------
    wildcards_tuple : tuple
        Wildcards as frozen tuple for caching

    Returns
    -------
    dict
        Fully resolved config with scenario and wildcard overrides applied
    """
    # Convert back to wildcards dict
    wildcards = dict(wildcards_tuple)

    # Start with base or scenario config
    if config["run"].get("scenarios", {}).get("enable", False) and "run" in wildcards:
        scenario_name = wildcards["run"]
        if scenario_name not in scenarios:
            raise ValueError(
                f"Scenario {scenario_name} not found in {config['run']['scenarios']['file']}"
            )
        base = scenario_config(scenario_name)  # Already cached
    else:
        base = copy.deepcopy(config)

    return base


def get_config(w):
    """
    Get full scenario-aware config for given wildcards.

    This function returns the complete config dictionary with scenario overrides
    (if enabled) and wildcard-based overrides applied.

    Parameters
    ----------
    w : wildcards or dict
        Snakemake wildcards object or dict containing wildcard values

    Returns
    -------
    dict
        Fully resolved config dictionary

    Examples
    --------
    In a Snakemake rule:
        params:
            cfg=lambda w: get_config(w)

    In a helper function:
        def my_function(w):
            cfg = get_config(w)
            return cfg["electricity"]["renewable_carriers"]
    """
    # Convert wildcards to hashable tuple for caching
    wildcards_tuple = tuple(sorted(w.items()))
    return _get_config_cached(wildcards_tuple)


def static_getter(wildcards, keys, default):
    """Getter function for static config values."""
    return navigate_config(config, keys, default)


def dynamic_getter(wildcards, keys, default):
    """Getter function for dynamic config values based on scenario."""
    if "run" not in wildcards.keys():
        return navigate_config(config, keys, default)
    scenario_name = wildcards.run
    if scenario_name not in scenarios:
        raise ValueError(
            f"Scenario {scenario_name} not found in file {config['run']['scenarios']['file']}."
        )
    config_with_scenario = scenario_config(scenario_name)
    return navigate_config(config_with_scenario, keys, default)


def config_provider(*keys, default=None):
    """Dynamically provide config values based on 'run' -> 'name'.

    Usage in Snakemake rules would look something like:
    params:
        my_param=config_provider("key1", "key2", default="some_default_value")
    """
    # Using functools.partial to freeze certain arguments in our getter functions.
    if config["run"].get("scenarios", {}).get("enable", False):
        return partial(dynamic_getter, keys=keys, default=default)
    else:
        return partial(static_getter, keys=keys, default=default)


def run_wildcards(run: str) -> Wildcards:
    """Return the wildcards of `run` for evaluating input functions and config providers."""
    return Wildcards(fromdict={"run": run})


def last_horizon(w: Wildcards) -> list[int]:
    """Return the last planning horizon of the `run` wildcard as a list."""
    return config_provider("planning_horizons")(w)[-1:]


def expand_runs(
    patterns: str | list[str],
    runs: list[str] = RUNS,
    horizons: Callable[[Wildcards], list[int]] = config_provider("planning_horizons"),
    **wildcards,
) -> list[str]:
    """Expand `patterns` over `runs` and the `horizons` of each run."""
    files = []
    for run_name in runs:
        horizon = horizons(run_wildcards(run_name))
        files += expand(patterns, run=run_name, horizon=horizon, **wildcards)
    return list(dict.fromkeys(files))


def runs_with(*keys: str, runs: list[str] = RUNS) -> list[str]:
    """Return the `runs` for which the config value at `keys` is truthy."""
    return [run for run in runs if config_provider(*keys)(run_wildcards(run))]


# Retrieval is disabled while reading from a populated local cache
# Validated config coerces the strings that nested `--config` overrides pass
LOCAL_CACHE = validated_config.data.local_cache
LOCAL_CACHE_READ = LOCAL_CACHE["enable"] and not LOCAL_CACHE["fill"]
LOCAL_CACHE_MANIFEST = Path(LOCAL_CACHE["directory"], ".collected")


def dataset_version(
    name: str,
    all_versions: bool = False,
    **dataset_config_overrides: str,
) -> pd.Series | pd.DataFrame:
    """
    Return the dataset version information and url for a given dataset name.

    The dataset name is used to determine the source and version of the dataset from the configuration.
    Then the 'data/versions.csv' file is queried to find the matching dataset entry.

    Parameters
    ----------
    name : str
        The name of the dataset to retrieve version information for.
    all_versions: bool
        Whether to return all supported versions instead of the configured one.
    **dataset_config_overrides : str
        entries to override the dataset config for the given `name`.

    Returns
    -------
    pd.Series | pd.DataFrame
        If `all_versions=False` (default), returns a pandas Series containing the dataset
        version information for the configured version, including source, version, tags, and URL.
        If `all_versions=True`, returns a pandas DataFrame containing version information
        for all versions of the dataset.
    """
    dataset_config = {**config["data"][name], **dataset_config_overrides}
    data_version_files = config["data"]["version_files"]

    data_versions = load_data_versions(
        *(
            (PROJ_DIR / path if not (path := Path(file)).is_absolute() else path)
            for file in data_version_files
        )
    )

    dataset = data_versions.loc[
        (data_versions["dataset"] == name)
        & (data_versions["source"] == dataset_config["source"])
        & (data_versions["supported"])  # Limit to supported versions only
    ]

    if dataset.empty:
        raise ValueError(
            f"Dataset '{name}' with source '{dataset_config['source']}' not found in {data_version_files}."
        )

    if all_versions:
        return dataset

    version_mask = (
        data_versions["version"] == dataset_config["version"]
        if "latest" != dataset_config["version"]
        else True
    ) & (data_versions["latest"] if "latest" == dataset_config["version"] else True)
    dataset = dataset.loc[version_mask]

    if dataset.empty:
        raise ValueError(
            f"Dataset '{name}' with source '{dataset_config['source']}' for '{dataset_config['version']}' not found in {data_version_files}."
        )

    # Return single-row DataFrame as a Series
    dataset = dataset.squeeze()

    # Generate output folder path, in the local cache or the versioned `data` directory
    if LOCAL_CACHE["enable"]:
        dataset["folder"] = Path(
            LOCAL_CACHE["directory"], name, dataset["version"]
        ).as_posix()
    else:
        dataset["folder"] = Path(
            "data", name, dataset["source"], dataset["version"]
        ).as_posix()

    return dataset


def solver_threads(w):
    solver_options = config_provider("solving", "solver_options")(w)
    option_set = config_provider("solving", "solver", "options")(w)
    solver_option_set = solver_options[option_set]
    threads = solver_option_set.get("threads") or solver_option_set.get("Threads") or 4
    return threads


def msv_solver_threads(w):
    """Return solver thread count for the CBA MSV extraction solve.

    Resolves threads from the effective MSV solving config, obtained by merging
    `cba.msv_extraction.solving` over the top-level `solving` config, mirroring
    the merge performed in `solve_cba_msv_extraction.py`.

    Parameters
    ----------
    w : snakemake.io.Wildcards
        Rule wildcards used to resolve the active scenario config.

    Returns
    -------
    int
        Number of solver threads, defaulting to 4 when unset.
    """
    solving = copy.deepcopy(config_provider("solving")(w))
    update_config(solving, config_provider("cba", "msv_extraction", "solving")(w))
    option_set = solving["solver"]["options"]
    solver_option_set = solving.get("solver_options", {}).get(option_set, {})
    threads = solver_option_set.get("threads") or solver_option_set.get("Threads") or 4
    return threads


def input_custom_extra_functionality(w):
    path = config_provider(
        "solving", "options", "custom_extra_functionality", default=False
    )(w)
    if path:
        return os.path.join(os.path.dirname(workflow.snakefile), path)
    return []


def cost_year(w):
    """Return the year of the cost assumptions used for the requested horizon."""
    return config_provider("costs", "year")(w) or w.horizon


def solved_previous_horizon(w):
    horizons = config_provider("planning_horizons")(w)
    i = horizons.index(int(w.horizon))
    horizon_p = str(horizons[i - 1])

    return RESULTS + "networks/solved_" + horizon_p + ".nc"


def input_cutout(wildcards, cutout_names="default"):

    cutouts_path = dataset_version("cutout")["folder"]

    if cutout_names == "default":
        cutout_names = config_provider("atlite", "default_cutout")(wildcards)

    if isinstance(cutout_names, list):
        return [f"{cutouts_path}/{cn}.nc" for cn in cutout_names]
    else:
        return f"{cutouts_path}/{cutout_names}.nc"
