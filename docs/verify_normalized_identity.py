#!/usr/bin/env python3
"""Check v0.1.22 diagnostics data equality allowing only run-local metadata."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from netCDF4 import Dataset

HERE = Path(__file__).resolve().parent
CLIMATE = HERE.parent / "v022_99b5_six_month_codex_v1"
sys.path.insert(0, str(CLIMATE))
from verify_version_only_identity import (  # noqa: E402
    PARENT, PARENT_SEAL, SCRATCH, check_parent, audit, sha,
)

JOB = "7054453"
CANDIDATE = SCRATCH / "full" / JOB
PATH_ATTRIBUTES = (
    "era5_pressure_levels_path", "era5_single_levels_path",
    "well_mixed_gas_path", "ozone_path", "upper_radiative_cap_path",
    "cmip_aerosol_stratospheric_path", "cmip_aerosol_background_path",
    "cmip_aerosol_plumes_path", "era5_land_state_path",
    "ocean_initial_condition_directory",
)
VOLATILE_ATTRIBUTES = set(PATH_ATTRIBUTES) | {"created_at_utc"}
NETCDF_FILES = (
    *(f"months/1993-{month:02d}/{name}" for month in range(1, 7)
      for name in ("monthly.nc", "toa_monthly.nc", "wind.nc")),
    "diagnostics.nc", "eddy_6hourly.nc", "monthly.nc", "toa_monthly.nc",
    "wind.nc",
)
CONFIG_FILES = (
    "config/production.yml", "config/production_six_month.yml",
    "config/ecco_calendar_centred_1993_01.sha256",
)


def require(ok: bool, message: str) -> None:
    if not ok:
        raise ValueError(message)


def equal(a: object, b: object) -> bool:
    try:
        return bool(np.array_equal(np.asarray(a), np.asarray(b), equal_nan=True))
    except TypeError:
        return bool(np.array_equal(np.asarray(a), np.asarray(b)))


def compare_diagnostics() -> dict:
    old = PARENT / "model_output" / "diagnostics.nc"
    new = CANDIDATE / "model_output" / "diagnostics.nc"
    with Dataset(old) as a, Dataset(new) as b:
        dims_a = [(name, len(dim), dim.isunlimited()) for name, dim in a.dimensions.items()]
        dims_b = [(name, len(dim), dim.isunlimited()) for name, dim in b.dimensions.items()]
        require(dims_a == dims_b, "diagnostic dimensions changed")
        require(set(a.ncattrs()) == set(b.ncattrs()), "global attribute inventory changed")
        changed = sorted(name for name in a.ncattrs()
                         if not equal(a.getncattr(name), b.getncattr(name)))
        require(set(changed) == VOLATILE_ATTRIBUTES,
                f"unexpected global attributes differ: {changed}")
        old_prefix = str(PARENT / "repo") + "/"
        new_prefix = str(CANDIDATE / "repo") + "/"
        for name in PATH_ATTRIBUTES:
            x, y = a.getncattr(name), b.getncattr(name)
            require(isinstance(x, str) and isinstance(y, str)
                    and x.startswith(old_prefix) and y.startswith(new_prefix)
                    and x.removeprefix(old_prefix) == y.removeprefix(new_prefix),
                    f"run-local path metadata differs beyond prefix: {name}")
        require(set(a.variables) == set(b.variables), "diagnostic variable inventory changed")
        variable_digests = {}
        for name in a.variables:
            x, y = a.variables[name], b.variables[name]
            require(x.dimensions == y.dimensions and x.shape == y.shape
                    and x.dtype == y.dtype, f"variable schema changed: {name}")
            require(set(x.ncattrs()) == set(y.ncattrs())
                    and all(equal(x.getncattr(attr), y.getncattr(attr))
                            for attr in x.ncattrs()),
                    f"variable attributes changed: {name}")
            x.set_auto_maskandscale(False)
            y.set_auto_maskandscale(False)
            left = np.asarray(x[:]).tobytes()
            right = np.asarray(y[:]).tobytes()
            require(left == right, f"variable data changed: {name}")
            variable_digests[name] = hashlib.sha256(left).hexdigest()
    return {
        "dimensions": dims_a,
        "variable_count": len(variable_digests),
        "variable_data_sha256": variable_digests,
        "allowed_global_attribute_differences": changed,
        "parent_diagnostics_sha256": sha(old),
        "candidate_diagnostics_sha256": sha(new),
    }


def verify(output: Path) -> None:
    require(not output.exists() and output.parent.is_dir(), "output exists or parent absent")
    require(audit(JOB, "full", None).startswith(f"PASS full {JOB}"),
            "candidate science audit failed")
    check_parent()
    require(sha(PARENT / "result.sha256") == PARENT_SEAL, "parent seal changed")
    require(len(NETCDF_FILES) == 23, "NetCDF inventory changed")
    byte_results = {}
    for name in NETCDF_FILES:
        left = sha(PARENT / "model_output" / name)
        right = sha(CANDIDATE / "model_output" / name)
        byte_results[name] = left == right
    require({name for name, same in byte_results.items() if not same}
            == {"diagnostics.nc"}, "NetCDF byte differences beyond diagnostics")
    require(all(sha(PARENT / "repo" / name) == sha(CANDIDATE / "repo" / name)
                for name in CONFIG_FILES), "production config bytes differ")
    diagnostics = compare_diagnostics()
    report = {
        "schema": "v022_version_only_normalized_science_identity_v1",
        "parent_job": 6814616,
        "candidate_job": int(JOB),
        "parent_result_manifest_sha256": PARENT_SEAL,
        "candidate_result_manifest_sha256": sha(CANDIDATE / "result.sha256"),
        "byte_equal_netcdf_files": sorted(name for name, same in byte_results.items() if same),
        "byte_equal_config_files": list(CONFIG_FILES),
        "diagnostics": diagnostics,
        "scientific_data_equal": True,
        "file_byte_equal": False,
    }
    output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print("V022_NORMALIZED_SCIENCE_IDENTITY_PASS", "report_sha256=" + sha(output))


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: verify_normalized_identity.py OUTPUT.json")
    try:
        verify(Path(sys.argv[1]))
    except (OSError, ValueError) as error:
        print("V022_NORMALIZED_SCIENCE_IDENTITY_ERROR", error)
        raise SystemExit(1)
