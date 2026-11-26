#!/usr/bin/env python3
"""Add a sealed v0.1.22 score to the recent panel above the v0.1.17 history."""

import argparse
import hashlib
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


OLD_IMAGE_SHA256 = "b31036fe64be758d0a401a91a76dc1e8400211ca2cf041800805ba745b8205db"
OLD_RECORD_SHA256 = "f7a3c4f2f1a6e4385315c0462ef402ba57d9c9f1ac4fab7a8207ae2eb35f98d1"
RUNS = (
    ("Typical CMIP6 model", "typical_cmip6_onr8", "#adb8c2"),
    ("v0.1.19, six months", "v0.1.19 published 66742450", "#64748b"),
    ("v0.1.20, six months", "v0.1.20 reverted 66841309", "#087e8b"),
    ("v0.1.21, six months", "v0.1.21 53279", "#7951a8"),
)


def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def render(old_image, old_record, score_record, prefix,
           expected_record_sha, expected_score_manifest_sha,
           expected_candidate_commit, expected_candidate_result_sha,
           allow_changed_mask=False):
    for path, expected in ((old_image, OLD_IMAGE_SHA256), (old_record, OLD_RECORD_SHA256)):
        if sha256(path) != expected:
            raise ValueError(f"historical source changed: {path}")
    old = json.loads(old_record.read_text())
    if (old["figure_sha256"] != OLD_IMAGE_SHA256
            or old["publication_status"] != "qualified_release_with_failed_score"
            or "v0_1_17" not in old["previous_columns_preserved"]):
        raise ValueError("historical scorecard status changed")
    if sha256(score_record) != expected_record_sha:
        raise ValueError("v0.1.22 climate scorecard record differs from expected digest")
    score = json.loads(score_record.read_text())
    if (score["schema"] != "readyesm_v022_joint_scorecard_v1"
            or score["score_result_manifest_sha256"] != expected_score_manifest_sha
            or score["cohort_model_count"] != 55
            or score["cohort_model_year_count"] != 1650):
        raise ValueError("v0.1.22 scorecard source changed")
    like_for_like = score["mask_audit_like_for_like"] is True
    expected_basis = "published_v021_mask" if like_for_like else "changed_five_run_common_mask"
    if score.get("comparison_basis") != expected_basis or (not like_for_like and not allow_changed_mask):
        raise ValueError("changed common mask requires explicit --allow-changed-mask and caveated source record")
    if score["source_commits"]["v0.1.21 53279"] != "396474675f78358401fcea445c4b805e1432a4d0":
        raise ValueError("v0.1.21 run source changed")
    candidate = score["candidate_run_label"]
    if (candidate not in score["onr8"] or candidate in (row[1] for row in RUNS)
            or score["source_commits"][candidate] != expected_candidate_commit
            or score["candidate_run_result_sha256"] != expected_candidate_result_sha):
        raise ValueError("v0.1.22 candidate source or result differs")
    runs = (*RUNS, ("v0.1.22, six months", candidate, "#b4553f"))
    values = [score["typical_cmip6_onr8"]] + [score["onr8"][name] for _, name, _ in runs[1:]]
    if any(not math.isfinite(value) or value <= 0 for value in values):
        raise ValueError("invalid overall score")
    if like_for_like and any(abs(score["onr8"][name] - value) > 1e-12 for name, value in (
        ("v0.1.19 published 66742450", 1.2005329938989227),
        ("v0.1.20 reverted 66841309", 1.160312966633957),
        ("v0.1.21 53279", 1.1788174284367607),
    )):
        raise ValueError("published historical overall scores changed")
    if not like_for_like and not any(row["added_cells"] or row["removed_cells"]
                                     for row in score["mask_changed_cells"].values()):
        raise ValueError("changed-mask record has no changed cells")

    historical = plt.imread(old_image)
    height, width = historical.shape[:2]
    if (width, height) != (3695, 2785):
        raise ValueError("historical figure dimensions changed")
    total_height = 4020
    old_fraction = height / total_height
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig = plt.figure(figsize=(width / 200, total_height / 200), dpi=200, facecolor="white")
    ax_old = fig.add_axes([0, 0, 1, old_fraction])
    ax_old.imshow(historical, interpolation="nearest", aspect="auto")
    ax_old.set_axis_off()

    fig.text(.5, .985, "ReadyESM v0.1.22 · recent climate scores",
             ha="center", va="top", fontsize=23, weight="bold", color="#24323c")
    subtitle = ("January–June 1993 runs from the same observed start · March–June scored · 55 CMIP6 models"
                if like_for_like else
                "March–June scores share a changed five-run mask · historical bars recalculated")
    fig.text(.5, .956, subtitle,
             ha="center", va="top", fontsize=12, color="#4c5964")
    ax = fig.add_axes([.19, .755, .69, .175])
    y = list(range(len(runs)))
    ax.barh(y, values, color=[row[2] for row in runs], height=.60)
    display_labels = [row[0] + (" (recalculated)" if not like_for_like and 1 <= i <= 3 else "")
                      for i, row in enumerate(runs)]
    ax.set_yticks(y, display_labels, fontsize=11)
    ax.invert_yaxis()
    ax.set_xlim(0, max(1.86, 1.18 * max(values)))
    ax.set_xlabel("Eight-field overall error ratio · lower is better", fontsize=11)
    ax.grid(axis="x", color="#e5e9ed", linewidth=.8)
    ax.set_axisbelow(True)
    ax.tick_params(axis="y", length=0)
    for index, value in enumerate(values):
        ax.text(value + .025, index, f"{value:.2f}", va="center", fontsize=12, weight="bold")
    fig.text(.5, .721,
             "At 850 hPa, ERA5 pressure selects places above ground. Some models may still contribute below-ground values, affecting rankings.",
             ha="center", va="top", fontsize=10, color="#4c5964")
    lower_note = ("The January/July history below uses a different 31-day method. The v0.1.19 release notes list the checks it did not pass."
                  if like_for_like else
                  "Historical six-month bars above differ from their published values because the common mask changed; the 31-day history below is separate.")
    fig.text(.5, .704, lower_note,
             ha="center", va="top", fontsize=10, color="#4c5964")

    png = Path(str(prefix) + ".png")
    pdf = Path(str(prefix) + ".pdf")
    meta_path = Path(str(prefix) + ".json")
    if any(path.exists() for path in (png, pdf, meta_path)):
        raise FileExistsError("choose an unused output prefix")
    png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(png, dpi=200, facecolor="white")
    fig.savefig(pdf, facecolor="white")
    plt.close(fig)
    metadata = {
        "schema": "readyesm_v022_version_history_separate_methods_v1",
        "historical_v019_image_sha256": sha256(old_image),
        "historical_v019_record_sha256": sha256(old_record),
        "v022_scorecard_record_sha256": sha256(score_record),
        "v022_score_result_manifest_sha256": expected_score_manifest_sha,
        "v022_run_source_commit": expected_candidate_commit,
        "v022_run_result_sha256": expected_candidate_result_sha,
        "v022_mask_audit_sha256": score["mask_audit_sha256"],
        "mask_audit_like_for_like": like_for_like,
        "comparison_basis": expected_basis,
        "historical_published_onr8": score["historical_published_onr8"],
        "historical_recomputed_onr8": score["historical_recomputed_onr8"],
        "mask_changed_cells": score["mask_changed_cells"],
        "historical_v017_preserved": True,
        "cmip6_model_count": 55,
        "cmip6_model_year_count": 1650,
        "six_month_onr8": {label: value for (label, _, _), value in zip(runs, values)},
        "method_note": "The January-June 1993 panel uses one continuous run per ReadyESM version, scoring March-June monthly means on the audited five-run common-valid mask. If this differs from the published v0.1.21 mask, historical bars are recalculated and labelled. The 850-hPa rule uses ERA5 ps > 87500 Pa plus shared finite data, so some model below-surface values may remain. The older January/July history retains v0.1.17 and is a separate 31-day comparison with different initial states. Neither establishes long-term climate skill.",
        "png_sha256": sha256(png),
        "pdf_sha256": sha256(pdf),
    }
    meta_path.write_text(json.dumps(metadata, indent=2, sort_keys=True) + "\n")
    print("V022_VERSION_HISTORY_FIGURE_PASS", png)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("historical_png", type=Path)
    parser.add_argument("historical_record", type=Path)
    parser.add_argument("v022_score_record", type=Path)
    parser.add_argument("output_prefix", type=Path)
    parser.add_argument("--record-sha", required=True)
    parser.add_argument("--score-manifest-sha", required=True)
    parser.add_argument("--candidate-commit", required=True)
    parser.add_argument("--candidate-result-sha", required=True)
    parser.add_argument("--allow-changed-mask", action="store_true",
                        help="render an explicitly caveated history panel if the audited five-run mask changed")
    args = parser.parse_args()
    for name in ("record_sha", "score_manifest_sha", "candidate_result_sha"):
        value = getattr(args, name)
        if len(value) != 64 or any(c not in "0123456789abcdef" for c in value):
            parser.error(f"{name} must be a lowercase SHA-256 digest")
    if len(args.candidate_commit) != 40 or any(c not in "0123456789abcdef" for c in args.candidate_commit):
        parser.error("candidate_commit must be a lowercase Git commit")
    render(args.historical_png, args.historical_record, args.v022_score_record,
           args.output_prefix, args.record_sha, args.score_manifest_sha,
           args.candidate_commit, args.candidate_result_sha,
           args.allow_changed_mask)
