#!/usr/bin/env python3
"""Verify the v0.1.22 publication figures against their source records."""

import argparse
import hashlib
import json
import re
import subprocess
import tomllib
from pathlib import Path


REQUIRED = {
    "scorecard.png", "scorecard.pdf",
    "readyesm_scorecard_versions.png", "readyesm_scorecard_versions.pdf",
    "development_scorecard.png", "development_scorecard.pdf",
    "development_scorecard_data.toml", "plot_development_scorecard.py",
    "docs/scorecard-v0.1.22-partc.json",
    "docs/readyesm_scorecard_versions_v022.json",
    "docs/development_scorecard_v022_provenance.json",
    "docs/readyesm_scorecard_versions_v019.png",
    "docs/readyesm_scorecard_versions_v019.json",
    "docs/plot-v0.1.22-scorecard.py", "docs/plot-v0.1.22-versions.py",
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


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_json(path):
    return json.loads(path.read_text())


def git(repo, *args):
    return subprocess.run(["git", "-C", str(repo), *args], check=True,
                          capture_output=True, text=True).stdout.strip()


def verify_development_inventory(inventory, base_inventory, science_commit):
    metadata = inventory.get("meta", {})
    releases = inventory.get("release", [])
    require(metadata.get("candidate_version") == "v0.1.22"
            and metadata.get("release_status") == "evidence_verified_for_v022"
            and metadata.get("candidate_source_commit") == science_commit,
            "development inventory is not a verified v0.1.22 release")
    require(isinstance(releases, list)
            and [row.get("version") for row in releases] ==
            [f"v0.1.{index}" for index in range(23)]
            and releases[-1].get("status") == "qualified"
            and releases[-1].get("direct_days") == 181.0,
            "development inventory release row is incomplete or unqualified")
    require("preview" not in metadata.get("as_of", "").lower()
            and "unreleased" not in metadata.get("publication_note", "").lower()
            and releases[-1].get("date") != "pending"
            and "pending" not in releases[-1].get("direct_label", "").lower()
            and any(term in releases[-1].get("evidence_scope", "").lower()
                    for term in ("onr8", "eight-field")),
            "development inventory still contains preview text or omits the score")
    require(releases[:-1] == base_inventory.get("release")
            and inventory.get("experiment") == base_inventory.get("experiment")
            and len(inventory.get("experiment", [])) == 20,
            "development inventory changed historical release or programme rows")
    require(";" not in metadata.get("publication_note", ""),
            "development card footer contains a semicolon")


def verify_publication_text(repo):
    for name in ("README.md", "HISTORY.md", "NOTES.md",
                 "docs/validation-v0.1.22.md"):
        require(";" not in (repo / name).read_text(),
                f"publication text contains a semicolon: {name}")
    history = (repo / "HISTORY.md").read_text()
    current = history.split("## 0.1.21", 1)[0]
    require("Current version: v0.1.22, 26 November 2026." in current
            and "## 0.1.22 — 2026-11-26" in current
            and all(token in current for token in ("1.106", "1.179",
                                                     "1.36", "1.10",
                                                     "1417", "672"))
            and "preview" not in current.lower()
            and "unreleased" not in current.lower(),
            "current HISTORY release text is incomplete")
    citation = (repo / "CITATION.cff").read_text()
    require(re.search(r"^version: 0\.1\.22$", citation, re.M) is not None
            and re.search(r"^date-released: 2026-11-26$", citation, re.M)
            is not None, "citation version or date differs")
    notes = (repo / "NOTES.md").read_text()
    require("1.36" in notes and "1.10" in notes
            and "long-term climate skill" in notes,
            "known-limits text omits a release caveat")


def verify(repo, science_commit, tag_commit, run_seal_sha, score_seal_sha):
    repo = repo.resolve(strict=True)
    require(git(repo, "rev-parse", "--show-toplevel") == str(repo),
            "figure checkout is not the repository root")
    require(git(repo, "rev-parse", "HEAD") == tag_commit,
            "figure checkout is not the expected tag-target commit")
    require(not git(repo, "status", "--porcelain", "--untracked-files=all"),
            "figure checkout has uncommitted or untracked files")
    verify_publication_text(repo)
    manifest = read_json(repo / "docs/release_figure_manifest.json")
    require(manifest.get("schema") == "readiesm_v022_release_figure_manifest_v1"
            and manifest.get("release") == "v0.1.22", "not a v0.1.22 figure manifest")
    require(manifest.get("science_source_commit") == science_commit,
            "figure manifest science commit differs")
    require(manifest.get("production_run_result_manifest_sha256") == run_seal_sha
            and manifest.get("score_result_manifest_sha256") == score_seal_sha,
            "figure manifest run or score seal differs")
    files = manifest.get("files")
    require(isinstance(files, dict) and REQUIRED <= files.keys(),
            "figure manifest omits a required file")
    for name, expected in files.items():
        require(isinstance(name, str) and name and not name.startswith("/")
                and ".." not in Path(name).parts, "unsafe figure manifest path")
        path = repo / name
        require(path.is_file() and not path.is_symlink(), f"missing or nonregular file: {name}")
        require(path.resolve().is_relative_to(repo), f"figure file escapes repository: {name}")
        require(digest(path) == expected, f"figure manifest hash differs: {name}")

    card = read_json(repo / "docs/scorecard-v0.1.22-partc.json")
    versions = read_json(repo / "docs/readyesm_scorecard_versions_v022.json")
    development = read_json(repo / "docs/development_scorecard_v022_provenance.json")
    readme_figures = read_json(repo / "docs/readiesm-v0.1.22-figure-manifest.json")
    normalized = read_json(repo / "docs/readiesm-v0.1.22-normalized-science-identity.json")
    physical = read_json(repo / "docs/v0.1.22-physical-readout.json")
    restart = read_json(repo / "docs/v0.1.22-native-restart-audit.json")
    mask_audit = read_json(repo / "docs/v0.1.22-joint-mask-audit.json")
    archive = read_json(repo / "docs/readyesm_scorecard_versions_v019.json")
    require(card.get("schema") == "readyesm_v022_joint_scorecard_v1",
            "unexpected climate card record")
    candidate = card.get("candidate_run_label")
    require(candidate in card.get("source_commits", {})
            and card["source_commits"][candidate] == science_commit,
            "climate card uses another science source")
    require(card.get("candidate_run_result_sha256") == run_seal_sha
            and card.get("score_result_manifest_sha256") == score_seal_sha,
            "climate card run or score seal differs")
    require(versions.get("schema") == "readyesm_v022_version_history_separate_methods_v1"
            and versions.get("v022_run_source_commit") == science_commit
            and versions.get("v022_run_result_sha256") == run_seal_sha
            and versions.get("v022_score_result_manifest_sha256") == score_seal_sha,
            "version history source or seal differs")
    require(versions.get("v022_scorecard_record_sha256") ==
            digest(repo / "docs/scorecard-v0.1.22-partc.json"),
            "version history does not bind the climate card")
    require(versions.get("historical_v017_preserved") is True
            and "v0_1_17" in archive.get("previous_columns_preserved", [])
            and versions.get("historical_v019_record_sha256") ==
            digest(repo / "docs/readyesm_scorecard_versions_v019.json"),
            "v0.1.17 history provenance is missing")
    require(development.get("schema") == "readiesm_v022_development_scorecard_provenance_v1"
            and development.get("release") == "v0.1.22"
            and development.get("model_source_commit") == science_commit
            and development.get("production_run_result_manifest_sha256") == run_seal_sha
            and development.get("joint_score_result_manifest_sha256") == score_seal_sha,
            "development scorecard source or seal differs")
    for record, stem in ((card, "scorecard"), (versions, "readyesm_scorecard_versions"),
                         (development, "development_scorecard")):
        for suffix in ("png", "pdf"):
            name = f"{stem}.{suffix}"
            require(record.get(f"{suffix}_sha256") == files[name],
                    f"{stem} record does not bind root {suffix}")
    require(development.get("data_sha256") == files["development_scorecard_data.toml"]
            and development.get("renderer_sha256") == files["plot_development_scorecard.py"]
            and development.get("restart_audit_sha256") ==
            files["docs/v0.1.22-native-restart-audit.json"],
            "development card data or renderer differs")
    require(restart.get("schema") == "v022_calendar_restart_terminal_audit_v2"
            and restart.get("status") == "PASS"
            and restart.get("source_commit") == science_commit
            and restart.get("jobs") == {"control": "7084946", "resume": "7084950",
                                        "compare": "7084958"}
            and restart.get("radiation_restart_state_exact") is True
            and restart.get("netcdf_pairs_compared") == 13
            and restart.get("diagnostics_process_local_aerosol_writes") ==
            {"control": 1417, "resume": 672}
            and restart.get("v2_failed_audit_job") == "7084961",
            "native restart audit differs")
    require(readme_figures.get("schema") == "v022_exact_release_readme_figures_v1"
            and readme_figures.get("job") == 7054453
            and readme_figures.get("source_commit") == science_commit
            and readme_figures.get("source_result_manifest_sha256") == run_seal_sha
            and "PASS full 7054453" in readme_figures.get("science_audit_output", "")
            and "V022_NORMALIZED_SCIENCE_IDENTITY_PASS" in
            readme_figures.get("normalized_science_identity_output", ""),
            "README figure source, run seal or audits differ")
    require(normalized.get("schema") == "v022_version_only_normalized_science_identity_v1"
            and normalized.get("candidate_job") == 7054453
            and normalized.get("candidate_result_manifest_sha256") == run_seal_sha
            and normalized.get("scientific_data_equal") is True
            and normalized.get("file_byte_equal") is False
            and len(normalized.get("byte_equal_netcdf_files", [])) == 22
            and normalized.get("diagnostics", {}).get("variable_count") == 210,
            "normalized scientific identity record differs")
    readme_names = {
        "normalized_science_identity.json": "docs/readiesm-v0.1.22-normalized-science-identity.json",
        **{name: "docs/" + name for name in (
            "readiesm-v0.1.22-january-monthly.png",
            "readiesm-v0.1.22-january-monthly.json",
            "readiesm-v0.1.22-six-month-maps.png",
            "readiesm-v0.1.22-six-month-timelines.png",
            "readiesm-v0.1.22-six-month-figures.json",
        )},
    }
    require(set(readme_figures.get("files_sha256", {})) == set(readme_names)
            and all(readme_figures["files_sha256"][name] == files[destination]
                    for name, destination in readme_names.items()),
            "README figure manifest does not bind published images and records")
    require(readme_figures.get("renderer_sha256", {}).get("january") ==
            files["docs/plot-v0.1.22-january-monthly.py"]
            and readme_figures.get("renderer_sha256", {}).get("six_month") ==
            files["docs/plot-v0.1.22-full.py"]
            and readme_figures.get("renderer_sha256", {}).get("normalized_identity_auditor") ==
            files["docs/verify_normalized_identity.py"],
            "README render or identity recipes changed")
    require(physical.get("source_commit") == science_commit
            and physical.get("science_result_manifest_sha256") == run_seal_sha
            and physical.get("schema") == "v022_99b5_release_physical_v2",
            "physical readout source or seal differs")
    require(mask_audit.get("candidate_score_sha256") == card.get("score_json_sha256")
            and mask_audit.get("candidate_masks_sha256") == card.get("common_masks_sha256")
            and mask_audit.get("like_for_like") is card.get("mask_audit_like_for_like"),
            "joint mask audit does not bind scorecard")
    inventory = tomllib.loads((repo / "development_scorecard_data.toml").read_text())
    base_inventory = tomllib.loads(git(
        repo, "show", f"{science_commit}:development_scorecard_data.toml"))
    verify_development_inventory(inventory, base_inventory, science_commit)
    require(versions.get("historical_v019_image_sha256") ==
            files["docs/readyesm_scorecard_versions_v019.png"],
            "historical image differs")
    return {"verdict": "V022_RELEASE_FIGURE_MANIFEST_PASS",
            "manifest_sha256": digest(repo / "docs/release_figure_manifest.json"),
            "science_source_commit": science_commit,
            "tag_target_commit": tag_commit,
            "production_run_result_manifest_sha256": run_seal_sha,
            "score_result_manifest_sha256": score_seal_sha,
            "verified_file_count": len(files)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repo", type=Path)
    parser.add_argument("science_commit")
    parser.add_argument("tag_commit")
    parser.add_argument("run_seal_sha")
    parser.add_argument("score_seal_sha")
    args = parser.parse_args()
    for label, value, size in (("science commit", args.science_commit, 40),
                               ("tag commit", args.tag_commit, 40),
                               ("run seal", args.run_seal_sha, 64),
                               ("score seal", args.score_seal_sha, 64)):
        if len(value) != size or any(c not in "0123456789abcdef" for c in value):
            parser.error(f"{label} must be lowercase hexadecimal ({size} characters)")
    print(json.dumps(verify(args.repo, args.science_commit, args.tag_commit, args.run_seal_sha,
                            args.score_seal_sha), indent=2, sort_keys=True))
