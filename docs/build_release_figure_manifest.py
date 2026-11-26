#!/usr/bin/env python3
"""Build the final v0.1.22 figure manifest after all three cards are rendered."""

import argparse
import hashlib
import json
import re
import subprocess
from pathlib import Path


NEW_FILES = {
    "scorecard.png", "scorecard.pdf",
    "readyesm_scorecard_versions.png", "readyesm_scorecard_versions.pdf",
    "development_scorecard.png", "development_scorecard.pdf",
    "development_scorecard_data.toml", "plot_development_scorecard.py",
    "docs/scorecard-v0.1.22-partc.json",
    "docs/readyesm_scorecard_versions_v022.json",
    "docs/development_scorecard_v022_provenance.json",
    "docs/readyesm_scorecard_versions_v019.png",
    "docs/readyesm_scorecard_versions_v019.json",
    "docs/plot-v0.1.22-scorecard.py",
    "docs/plot-v0.1.22-versions.py",
    "docs/readiesm-v0.1.22-january-monthly.png",
    "docs/readiesm-v0.1.22-january-monthly.json",
    "docs/readiesm-v0.1.22-six-month-maps.png",
    "docs/readiesm-v0.1.22-six-month-timelines.png",
    "docs/readiesm-v0.1.22-six-month-figures.json",
    "docs/readiesm-v0.1.22-figure-manifest.json",
    "docs/readiesm-v0.1.22-normalized-science-identity.json",
    "docs/plot-v0.1.22-january-monthly.py",
    "docs/plot-v0.1.22-full.py",
    "docs/verify_normalized_identity.py",
    "docs/v0.1.22-joint-mask-audit.json",
    "docs/v0.1.22-physical-readout.json",
    "docs/v0.1.22-native-restart-audit.json",
    "docs/v0.1.22-native-restart-auditor.py",
    "docs/build_release_figure_manifest.py",
    "docs/verify_release_figure_manifest.py",
}


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_json(path):
    return json.loads(path.read_text())


def build(repo, science_commit, run_seal, score_seal):
    repo = repo.resolve(strict=True)
    old = json.loads(subprocess.run(
        ["git", "-C", str(repo), "show",
         f"{science_commit}:docs/release_figure_manifest.json"],
        check=True, capture_output=True, text=True).stdout)
    if old.get("schema") != "readiesm_v021_release_figure_manifest_v1" or old.get("release") != "v0.1.21":
        raise ValueError("expected the published v0.1.21 manifest as the base")

    card = read_json(repo / "docs/scorecard-v0.1.22-partc.json")
    versions = read_json(repo / "docs/readyesm_scorecard_versions_v022.json")
    development = read_json(repo / "docs/development_scorecard_v022_provenance.json")
    readme_figures = read_json(repo / "docs/readiesm-v0.1.22-figure-manifest.json")
    normalized = read_json(repo / "docs/readiesm-v0.1.22-normalized-science-identity.json")
    physical = read_json(repo / "docs/v0.1.22-physical-readout.json")
    restart = read_json(repo / "docs/v0.1.22-native-restart-audit.json")
    candidate = card.get("candidate_run_label")
    if (card.get("schema") != "readyesm_v022_joint_scorecard_v1"
            or versions.get("schema") != "readyesm_v022_version_history_separate_methods_v1"
            or development.get("schema") != "readiesm_v022_development_scorecard_provenance_v1"
            or card.get("cohort_model_count") != 55
            or card.get("cohort_model_year_count") != 1650
            or not isinstance(card.get("mask_audit_like_for_like"), bool)
            or not candidate or card.get("source_commits", {}).get(candidate) != science_commit
            or card.get("candidate_run_result_sha256") != run_seal
            or card.get("score_result_manifest_sha256") != score_seal
            or versions.get("v022_run_source_commit") != science_commit
            or versions.get("v022_run_result_sha256") != run_seal
            or versions.get("v022_score_result_manifest_sha256") != score_seal
            or development.get("model_source_commit") != science_commit
            or development.get("production_run_result_manifest_sha256") != run_seal
            or development.get("joint_score_result_manifest_sha256") != score_seal
            or development.get("restart_audit_sha256") !=
            sha(repo / "docs/v0.1.22-native-restart-audit.json")
            or restart.get("schema") != "v022_calendar_restart_terminal_audit_v2"
            or restart.get("status") != "PASS"
            or restart.get("source_commit") != science_commit
            or restart.get("jobs") != {"control": "7084946", "resume": "7084950",
                                       "compare": "7084958"}
            or restart.get("radiation_restart_state_exact") is not True
            or restart.get("netcdf_pairs_compared") != 13
            or restart.get("diagnostics_process_local_aerosol_writes") !=
            {"control": 1417, "resume": 672}
            or restart.get("v2_failed_audit_job") != "7084961"):
        raise ValueError("final figure records do not share the selected source and seals")
    if (readme_figures.get("schema") != "v022_exact_release_readme_figures_v1"
            or readme_figures.get("job") != 7054453
            or readme_figures.get("source_commit") != science_commit
            or readme_figures.get("source_result_manifest_sha256") != run_seal
            or normalized.get("schema") != "v022_version_only_normalized_science_identity_v1"
            or normalized.get("scientific_data_equal") is not True
            or normalized.get("file_byte_equal") is not False
            or normalized.get("candidate_result_manifest_sha256") != run_seal
            or physical.get("science_result_manifest_sha256") != run_seal
            or physical.get("source_commit") != science_commit):
        raise ValueError("README figures, normalized identity or physical readout differ")
    names_from_render = {
        "normalized_science_identity.json": "docs/readiesm-v0.1.22-normalized-science-identity.json",
        **{name: "docs/" + name for name in (
            "readiesm-v0.1.22-january-monthly.png",
            "readiesm-v0.1.22-january-monthly.json",
            "readiesm-v0.1.22-six-month-maps.png",
            "readiesm-v0.1.22-six-month-timelines.png",
            "readiesm-v0.1.22-six-month-figures.json",
        )},
    }
    if (set(readme_figures.get("files_sha256", {})) != set(names_from_render)
            or any(sha(repo / destination) != readme_figures["files_sha256"][name]
                   for name, destination in names_from_render.items())):
        raise ValueError("exact README figure hashes differ")

    names = set(old["files"]) | NEW_FILES
    files = {}
    for name in sorted(names):
        relative = Path(name)
        if relative.is_absolute() or ".." in relative.parts:
            raise ValueError(f"unsafe figure path: {name}")
        path = repo / relative
        if not path.is_file() or path.is_symlink() or not path.resolve().is_relative_to(repo):
            raise ValueError(f"missing or nonregular figure input: {name}")
        files[name] = sha(path)

    mask_basis = ("The five-run mask matches the published v0.1.21 mask."
                  if card.get("mask_audit_like_for_like") is True else
                  "The five-run mask differs from the published v0.1.21 mask; historical bars are recalculated.")
    return {
        "schema": "readiesm_v022_release_figure_manifest_v1",
        "release": "v0.1.22",
        "science_source_commit": science_commit,
        "production_run_result_manifest_sha256": run_seal,
        "score_result_manifest_sha256": score_seal,
        "scored_physics_source_commit": science_commit,
        "historical_v019_manifest_sha256": old["historical_v019_manifest_sha256"],
        "historical_v019_scorecard_archive": old["historical_v019_scorecard_archive"],
        "historical_v019_versions_archive": old["historical_v019_versions_archive"],
        "comparison_scope": ("One continuous January–June 1993 run per ReadyESM version. "
                             "March–June monthly fields use a five-run common-valid mask and "
                             "55 complete-case CMIP6 models. " + mask_basis +
                             " The 850-hPa rule uses ERA5 surface pressure, so some model "
                             "below-ground values may remain."),
        "development_card_method_note": development["scope"],
        "version_history_method_note": versions["method_note"],
        "files": files,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repo", type=Path)
    parser.add_argument("science_commit")
    parser.add_argument("run_seal_sha256")
    parser.add_argument("score_seal_sha256")
    args = parser.parse_args()
    for value, size in ((args.science_commit, 40),
                        (args.run_seal_sha256, 64), (args.score_seal_sha256, 64)):
        if not re.fullmatch(f"[0-9a-f]{{{size}}}", value):
            parser.error("commits and seals must be full lowercase hex")
    result = build(args.repo, args.science_commit,
                   args.run_seal_sha256, args.score_seal_sha256)
    output = args.repo / "docs/release_figure_manifest.json"
    output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print("V022_FIGURE_MANIFEST_BUILT", sha(output), len(result["files"]))


if __name__ == "__main__":
    main()
