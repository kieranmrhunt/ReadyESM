#!/usr/bin/env python3
"""Render a v0.1.22 climate card from a sealed and audited joint Part C score."""

import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import numpy as np


BASE_SCORE_SHA = "69449672e24f2ae4fb4f23ce75d5baf0be6b147a2c28b08111f2ec5b32ba370a"
BASE_MASK_SHA = "7e7db85dca45262765e245f3cde60de0c32f0742849ce51e34f9ebf38ecc3012"
MASK_AUDITOR_SHA = "48dc857e90df71799f550d681fdcc5758d9daec9d9b5bf5c1594dc3744bdddb3"
HISTORY = (
    ("v0.1.19 published 66742450", "v0.1.19", "#64748b", "816fc17d1fa1955002393abdbe80da57ceeae139"),
    ("v0.1.20 reverted 66841309", "v0.1.20", "#087e8b", "fba77cd3ffc42f0f9227f9cd2ca24840bb8ad396"),
    ("v0.1.21 53279", "v0.1.21", "#7951a8", "396474675f78358401fcea445c4b805e1432a4d0"),
)
HISTORICAL_ONR8 = (1.2005329938989227, 1.160312966633957, 1.1788174284367607)
NO_CAP = "v0.1.21 no cap 2495744"
NO_CAP_RESULT_SHA = "78126ba368375c16c3a0ed61c2061f92b379e005d1a8e9a2e7bfb32118b97190"
FIELDS = (
    ("t850", "Temperature 850 hPa"), ("t500", "Temperature 500 hPa"),
    ("t200", "Temperature 200 hPa"), ("u850", "Zonal wind 850 hPa"),
    ("u200", "Zonal wind 200 hPa"), ("cwv", "Column water vapour"),
    ("precip", "Precipitation"), ("olr", "Outgoing longwave"),
    ("osr", "Reflected shortwave"),
)
REGIONS = (
    ("nh_mid", "30–60°N"), ("subtropics", "20–30° N/S"),
    ("tropics", "20°S–20°N"), ("sh_mid", "30–60°S"),
    ("nh_polar", "60–90°N"), ("sh_polar", "60–90°S"),
)


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def matrix(run):
    values = np.array([
        [run["per_field"][field][region]["readyesm_rmse"] /
         run["per_field"][field][region]["cmip6_median_of_model_medians"]
         for region, _ in REGIONS]
        for field, _ in FIELDS
    ])
    if not np.all(np.isfinite(values)) or np.any(values <= 0):
        raise ValueError("invalid regional error ratio")
    return values


def validate_historical_basis(audit, allow_changed_mask):
    if audit["metadata_differences"] or audit["v021_run_identity_differences"]:
        raise ValueError("historical scorer or v0.1.21 run identity changed")
    historical = audit["historical_run_differences"]
    if (audit["missing_historical_runs"]
            or set(historical) != {*(row[0] for row in HISTORY), NO_CAP}
            or any(row["identity_fields"] for row in historical.values())):
        raise ValueError("joint score changed a historical run identity")
    mask_changed = any(row["added_cells"] or row["removed_cells"]
                       for row in audit["mask_differences"].values())
    like_for_like = audit["like_for_like"] is True
    if like_for_like:
        if (mask_changed or not audit["v021_normalizers_equal"]
                or abs(audit["v021_onr8_delta"]) > 1e-12
                or any(not row["normalizers_equal"]
                       or abs(row["onr8_delta"]) > 1e-12
                       or abs(row["onr9_delta"]) > 1e-12
                       for row in historical.values())):
            raise ValueError("historical-basis audit detail contradicts like-for-like PASS")
    elif not allow_changed_mask or not mask_changed:
        raise ValueError("changed common mask requires explicit --allow-changed-mask and audited changed cells")
    # A changed common mask may legitimately change the CMIP6 normalizers and
    # every historical score. The published values remain separate from the
    # recalculated bars on the new mask.
    return like_for_like


def render(score_path, seal_path, mask_audit_path, mask_auditor_path, candidate_label,
           candidate_commit, candidate_result_sha, expected_score_sha,
           expected_seal_sha, png_path, pdf_path, record_path,
           allow_changed_mask=False):
    score_path = score_path.resolve(strict=True)
    seal_path = seal_path.resolve(strict=True)
    mask_path = (score_path.parent / "common_masks.npz").resolve(strict=True)
    try:
        score_member = score_path.relative_to(seal_path.parent).as_posix()
        mask_member = mask_path.relative_to(seal_path.parent).as_posix()
    except ValueError as error:
        raise ValueError("score and masks must be under the sealed result directory") from error
    if score_path.name != "score.json" or mask_path.name != "common_masks.npz":
        raise ValueError("unexpected joint score filenames")
    if sha256(seal_path) != expected_seal_sha or sha256(score_path) != expected_score_sha:
        raise ValueError("joint score or result manifest differs from expected digest")
    sealed_members = {line.split("  ", 1)[1].removeprefix("./")
                      for line in seal_path.read_text().splitlines()}
    if not {score_member, mask_member}.issubset(sealed_members):
        raise ValueError("joint score manifest omits score or common masks")
    subprocess.run(["sha256sum", "--strict", "--quiet", "-c", seal_path.name],
                   cwd=seal_path.parent, check=True)
    audit = json.loads(mask_audit_path.read_text())
    if sha256(mask_auditor_path) != MASK_AUDITOR_SHA:
        raise ValueError("historical-mask auditor source differs from its pin")
    computed = subprocess.run([sys.executable, str(mask_auditor_path),
                               str(score_path), str(mask_path)],
                              capture_output=True, text=True, check=False)
    if computed.returncode not in (0, 1):
        raise ValueError("historical-mask auditor did not return a comparison")
    try:
        recomputed_audit = json.loads(computed.stdout)
    except json.JSONDecodeError as error:
        raise ValueError("historical-mask auditor did not return JSON") from error
    if audit != recomputed_audit or computed.returncode != (0 if audit["like_for_like"] is True else 1):
        raise ValueError("historical-mask audit differs from an independent rerun")
    if (audit["schema"] != "v022_partc_historical_basis_comparison_v1"
            or audit["auditor_sha256"] != MASK_AUDITOR_SHA
            or audit["baseline_score_sha256"] != BASE_SCORE_SHA
            or audit["baseline_masks_sha256"] != BASE_MASK_SHA
            or audit["candidate_score_sha256"] != expected_score_sha):
        raise ValueError("joint score has no matching historical-basis audit")
    score = json.loads(score_path.read_text())
    if score["schema"] != "readyesm_partc_amended_full_v3" or score["cohort_size"] != 55:
        raise ValueError("unexpected score protocol or cohort")
    if (sha256(mask_path) != score["common_masks_sha256"]
            or score["common_masks_sha256"] != audit["candidate_masks_sha256"]):
        raise ValueError("joint score does not match audited common masks")
    like_for_like = validate_historical_basis(audit, allow_changed_mask)
    if candidate_label in {row[0] for row in HISTORY}:
        raise ValueError("candidate label collides with historical run")
    runs = (*HISTORY, (candidate_label, "v0.1.22", "#b4553f", candidate_commit))
    for name, _, _, commit in runs:
        if name not in score["runs"]:
            raise ValueError("joint score omitted required run: " + name)
        if score["runs"][name]["source_commit"] != commit:
            raise ValueError("release run source changed: " + name)
    if (set(score["runs"]) != {*(row[0] for row in HISTORY), NO_CAP, candidate_label}
            or score["runs"][NO_CAP]["source_commit"] != HISTORY[2][3]
            or score["runs"][NO_CAP]["result_sha256"] != NO_CAP_RESULT_SHA):
        raise ValueError("joint mask omits or changes the historical no-cap control")
    if score["runs"][candidate_label]["result_sha256"] != candidate_result_sha:
        raise ValueError("candidate run result seal differs")

    values = [score["runs"][name]["onr8"] for name, *_ in runs]
    if like_for_like and any(abs(actual - expected) > 1e-12
                            for actual, expected in zip(values[:3], HISTORICAL_ONR8)):
        raise ValueError("published historical overall scores changed")
    typical = score["runs"][candidate_label]["cohort_median_of_model_medians_onr8"]
    maps = [matrix(score["runs"][name]) for name in (HISTORY[2][0], candidate_label)]
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig = plt.figure(figsize=(16, 13.0), facecolor="white")
    gs = fig.add_gridspec(2, 3, left=.13, right=.94, bottom=.23, top=.83,
                          width_ratios=[1, 1, .045], height_ratios=[.9, 2.6],
                          wspace=.18, hspace=.36)
    fig.text(.5, .965, "ReadyESM v0.1.22 · climate comparison", ha="center",
             va="top", fontsize=21, weight="bold", color="#24323c")
    subtitle = ("One January–June 1993 run per version · March–June scored · 55 CMIP6 models"
                if like_for_like else
                "March–June scored on a new five-run common mask · historical bars recalculated")
    fig.text(.5, .925, subtitle,
             ha="center", va="top", fontsize=11, color="#4c5964")

    ax = fig.add_subplot(gs[0, :2])
    labels = ["Typical CMIP6 model", *(row[1] for row in runs)]
    bars = [typical, *values]
    ax.barh(range(len(bars)), bars, color=["#b4bdc4", *(run[2] for run in runs)], height=.62)
    ax.set_yticks(range(len(bars)), labels)
    ax.invert_yaxis()
    ax.set_xlim(0, max(1.55, 1.18 * max(bars)))
    ax.set_xlabel("Eight-field overall error ratio · lower is better")
    ax.set_title("Overall error against ERA5", loc="left", weight="bold", pad=12)
    ax.grid(axis="x", color="#e5e9ed", lw=.8)
    ax.set_axisbelow(True)
    for i, value in enumerate(bars):
        ax.text(value + .025, i, f"{value:.2f}", va="center", fontsize=11, weight="bold")
    ax.text(.98, 1.04,
            f"v0.1.22 − v0.1.21: {values[3]-values[2]:+.3f} on this audited mask",
            transform=ax.transAxes, ha="right", color=runs[3][2], weight="bold")

    cmap = plt.get_cmap("RdBu_r")
    norm = TwoSlopeNorm(vmin=.5, vcenter=1, vmax=2.2)
    for col, (title, values_map) in enumerate(zip(("v0.1.21", "v0.1.22"), maps)):
        hm = fig.add_subplot(gs[1, col])
        image = hm.imshow(values_map, cmap=cmap, norm=norm, aspect="auto")
        hm.set_title(title + " · regional error ratios", loc="left", weight="bold", pad=12)
        hm.set_xticks(np.arange(len(REGIONS)), [label for _, label in REGIONS], rotation=45, ha="right")
        hm.set_yticks(np.arange(len(FIELDS)),
                      [label for _, label in FIELDS] if col == 0 else [""] * len(FIELDS))
        hm.tick_params(length=0)
        hm.set_xticks(np.arange(-.5, len(REGIONS), 1), minor=True)
        hm.set_yticks(np.arange(-.5, len(FIELDS), 1), minor=True)
        hm.grid(which="minor", color="white", linewidth=1.4)
        for row in range(values_map.shape[0]):
            for column in range(values_map.shape[1]):
                v = values_map[row, column]
                rgb = cmap(norm(v))
                brightness = .2126 * rgb[0] + .7152 * rgb[1] + .0722 * rgb[2]
                hm.text(column, row, f"{v:.2f}", ha="center", va="center",
                        color="white" if brightness < .47 else "#24323c", fontsize=8)
    cb = fig.colorbar(image, cax=fig.add_subplot(gs[1, 2]))
    cb.set_label("Regional error / typical CMIP6 model error")
    cb.set_ticks([.5, .75, 1, 1.5, 2.2])
    t500_nh = float(maps[1][1, 0])
    outcome = "meets" if t500_nh <= 1.10 else "misses"
    fig.text(.13, .139,
             f"30–60°N 500-hPa temperature: v0.1.22 ratio {t500_nh:.2f} · target ≤1.10 ({outcome} target)",
             fontsize=10, color="#285c8d" if outcome == "meets" else "#9a482f", weight="bold")
    fig.text(.13, .106, "Blue below 1: smaller error than the CMIP6 median. Red above 1: larger error. Values above 2.2 use the top colour.",
             fontsize=9, color="#4c5964")
    fig.text(.13, .077, "At 850 hPa, ERA5 pressure selects places above ground. Some models may still contribute below-ground values, affecting rankings.",
             fontsize=9, color="#4c5964")
    if not like_for_like:
        fig.text(.13, .048,
                 "Common mask differs from published v0.1.21; historical bars above are recalculated, not published values.",
                 fontsize=9, color="#4c5964")
    fig.text(.13, .025 if not like_for_like else .048,
             "One observed start and four scored months do not establish long-term climate skill or equilibrium.",
             fontsize=9, color="#4c5964")

    for path in (png_path, pdf_path, record_path):
        path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(png_path, dpi=170, facecolor="white")
    fig.savefig(pdf_path, facecolor="white")
    plt.close(fig)
    record = {
        "schema": "readyesm_v022_joint_scorecard_v1",
        "score_schema": score["schema"],
        "score_json_sha256": expected_score_sha,
        "score_result_manifest_sha256": expected_seal_sha,
        "mask_audit_sha256": sha256(mask_audit_path),
        "mask_auditor_sha256": MASK_AUDITOR_SHA,
        "mask_audit_like_for_like": like_for_like,
        "comparison_basis": "published_v021_mask" if like_for_like else "changed_five_run_common_mask",
        "historical_published_onr8": {row[0]: value for row, value in zip(HISTORY, HISTORICAL_ONR8)},
        "historical_recomputed_onr8": {row[0]: value for row, value in zip(HISTORY, values[:3])},
        "mask_changed_cells": {name: {key: int(row[key]) for key in ("added_cells", "removed_cells")}
                               for name, row in audit["mask_differences"].items()},
        "common_masks_sha256": score["common_masks_sha256"],
        "cohort_model_count": score["cohort_size"],
        "cohort_model_year_count": score["runs"][candidate_label]["pooled_model_years"],
        "source_commits": {name: commit for name, _, _, commit in runs},
        "joint_mask_input_runs": list(score["runs"]),
        "candidate_run_label": candidate_label,
        "candidate_run_result_sha256": candidate_result_sha,
        "onr8": {name: value for (name, *_), value in zip(runs, values)},
        "onr9": {name: score["runs"][name]["onr9"] for name, *_ in runs},
        "typical_cmip6_onr8": typical,
        "regional_error_ratio": {
            name: {
                field: {region: float(maps[i][row, column])
                        for column, (region, _) in enumerate(REGIONS)}
                for row, (field, _) in enumerate(FIELDS)
            } for i, name in enumerate((HISTORY[2][0], candidate_label))
        },
        "nh_mid_t500_target_ratio": 1.10,
        "nh_mid_t500_candidate_ratio": t500_nh,
        "nh_mid_t500_target_met": t500_nh <= 1.10,
        "area_fraction_of_era5_mask": score["area_fraction_of_era5_mask"],
        "method_note": "One continuous January–June 1993 run per version from the same observed start. March–June monthly means are scored equally on the audited five-run common-valid mask and 55 complete-case CMIP6 models. If that mask differs from the published v0.1.21 mask, the historical bars here are recalculated and the published values remain recorded separately. The 850-hPa rule uses ERA5 ps > 87500 Pa and shared finite data; some model values below their own surface may remain. One start does not establish long-term climate skill.",
        "png_sha256": sha256(png_path),
        "pdf_sha256": sha256(pdf_path),
    }
    record_path.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")
    print("V022_JOINT_SCORECARD_PASS", png_path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("score_json", "score_result_manifest", "mask_audit", "mask_auditor", "png", "pdf", "record"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--candidate-label", required=True)
    parser.add_argument("--candidate-commit", required=True)
    parser.add_argument("--candidate-result-sha", required=True)
    parser.add_argument("--score-sha", required=True)
    parser.add_argument("--seal-sha", required=True)
    parser.add_argument("--allow-changed-mask", action="store_true",
                        help="render an explicitly caveated card if the audited five-run common mask changed")
    args = parser.parse_args()
    for name in ("candidate_commit", "candidate_result_sha", "score_sha", "seal_sha"):
        value = getattr(args, name)
        if len(value) != (40 if name == "candidate_commit" else 64) or any(c not in "0123456789abcdef" for c in value):
            parser.error(f"{name} must be a lowercase hexadecimal digest")
    render(args.score_json, args.score_result_manifest, args.mask_audit, args.mask_auditor,
           args.candidate_label, args.candidate_commit, args.candidate_result_sha,
           args.score_sha, args.seal_sha, args.png, args.pdf, args.record,
           args.allow_changed_mask)
