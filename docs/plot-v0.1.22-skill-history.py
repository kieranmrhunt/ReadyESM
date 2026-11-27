#!/usr/bin/env python3
"""Plot the published six-month and older 31-day version scores separately."""

import hashlib
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


ROOT = Path(__file__).resolve().parent.parent
DOCS = ROOT / "docs"
RECENT = DOCS / "readyesm_scorecard_versions_v022.json"
OLDER = DOCS / "readyesm_scorecard_versions_v014_v016_summary.json"
HISTORY = {version: DOCS / f"readyesm_scorecard_versions_v0{version}.json"
           for version in (17, 18, 19)}
OLDER_VERSIONS = (14, 15, 16, 17, 18, 19)
OUT = DOCS / "readiesm-v0.1.22-skill-history"
EXPECTED_SOURCE_SHA = {
    RECENT: "2095246a59bf6bad83961bbad2a03421f993b9386a31f74711339734883f2965",
    OLDER: "792c5a0a4a54775e7dd344f198ac9587e6d3046156bd351fce1d3b729da68309",
    HISTORY[17]: "bae2a57c8736154df2d773fc500e77c9b71693417b7aa01ec8788ae1e9125ac9",
    HISTORY[18]: "257227b407f0928d95ce06b7c414914c313575c16c8cc89370bc60de247f7e94",
    HISTORY[19]: "f7a3c4f2f1a6e4385315c0462ef402ba57d9c9f1ac4fab7a8207ae2eb35f98d1",
}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def output(suffix):
    return Path(str(OUT) + suffix)


def main():
    for path, expected in EXPECTED_SOURCE_SHA.items():
        if digest(path) != expected:
            raise ValueError(f"historical score record changed: {path}")
    recent = json.loads(RECENT.read_text())
    if (recent["schema"] != "readyesm_v022_version_history_separate_methods_v1"
            or recent["comparison_basis"] != "changed_five_run_common_mask"
            or recent["cmip6_model_count"] != 55):
        raise ValueError("six-month source or scoring basis changed")
    six = recent["six_month_onr8"]
    six_labels = ["Typical CMIP6 model", *(f"v0.1.{v}" for v in (19, 20, 21, 22))]
    six_keys = ["Typical CMIP6 model", *(f"v0.1.{v}, six months" for v in (19, 20, 21, 22))]
    six_values = [six[key] for key in six_keys]
    older = json.loads(OLDER.read_text())
    if (older["schema"] != "readiesm_v016_31day_history_extract_v1"
            or set(older["onr9"]) != {f"v0.1.{v}" for v in (14, 15, 16)}):
        raise ValueError("older 31-day source changed")
    hist = {version: json.loads(path.read_text()) for version, path in HISTORY.items()}
    expected_schemas = {
        17: "readiesm_v017_canonical_history_stage_v1",
        18: "readiesm_v018_canonical_history_plain_publication_stage_v3",
        19: "readiesm_v019_version_history_stage_v1",
    }
    for version, record in hist.items():
        if record["schema"] != expected_schemas[version]:
            raise ValueError(f"v0.1.{version} history source changed")
    jan = [older["onr9"][f"v0.1.{v}"]["JAN"] if v <= 16
           else hist[v]["runs"]["JAN"]["onr9"] for v in OLDER_VERSIONS]
    jul = [older["onr9"][f"v0.1.{v}"]["JUL"] if v <= 16
           else hist[v]["runs"]["JUL"]["onr9"] for v in OLDER_VERSIONS]
    if any(not np.isfinite(value) or value <= 0 for value in (*six_values, *jan, *jul)):
        raise ValueError("invalid score")

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11,
                         "svg.fonttype": "none",
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10.8, 9.5),
                                    gridspec_kw={"height_ratios": [1.1, 1.35]},
                                    facecolor="white")
    fig.subplots_adjust(left=.18, right=.94, top=.88, bottom=.15, hspace=.46)
    fig.suptitle("ReadyESM version skill from observed starts", fontsize=19,
                 weight="bold", color="#24323c", y=.972)
    fig.text(.5, .925, "Lower error ratio is better · two different scoring methods",
             ha="center", color="#4c5964", fontsize=11)

    colors = ["#aab4bd", "#64748b", "#087e8b", "#7951a8", "#b4553f"]
    y = np.arange(len(six_values))
    ax1.barh(y, six_values, color=colors, height=.60)
    ax1.set_yticks(y, six_labels)
    ax1.invert_yaxis()
    ax1.set_xlim(0, 1.42)
    ax1.set_title("Six-month runs · March–June 1993 · eight fields", loc="left",
                  weight="bold", fontsize=13, pad=12)
    ax1.set_xlabel("Overall error / CMIP6 reference")
    ax1.grid(axis="x", color="#e5e9ed")
    ax1.set_axisbelow(True)
    for i, value in enumerate(six_values):
        ax1.text(value + .015, i, f"{value:.3f}", va="center", weight="bold")
    ax1.text(0, -.29, "v0.1.19–v0.1.21 recalculated on the v0.1.22 common mask",
             transform=ax1.transAxes, fontsize=9, color="#4c5964")

    yy = np.arange(len(OLDER_VERSIONS))
    width = .32
    ax2.barh(yy - width / 2, jan, height=width, label="January start", color="#346a9d")
    ax2.barh(yy + width / 2, jul, height=width, label="July start", color="#dd8b31")
    ax2.set_yticks(yy, [f"v0.1.{v}" for v in OLDER_VERSIONS])
    ax2.invert_yaxis()
    ax2.set_xlim(0, 1.25)
    ax2.axvline(1, color="#59636e", lw=1, linestyle="--")
    ax2.set_title("Earlier 31-day runs · nine fields",
                  loc="left", weight="bold", fontsize=13, pad=12)
    ax2.set_xlabel("Overall error / CMIP6 reference")
    ax2.grid(axis="x", color="#e5e9ed")
    ax2.set_axisbelow(True)
    handles, labels = ax2.get_legend_handles_labels()
    ax2.legend(handles, labels, frameon=False, ncol=2, loc="lower right",
               bbox_to_anchor=(1.0, 1.02))
    for i, (a, b) in enumerate(zip(jan, jul)):
        ax2.text(a + .012, i - width / 2, f"{a:.3f}", va="center", fontsize=10)
        ax2.text(b + .012, i + width / 2, f"{b:.3f}", va="center", fontsize=10)

    fig.text(.18, .080,
             "The panels use different fields, periods and masks. Earlier starting temperature and humidity also differ.",
             fontsize=9, color="#4c5964")
    fig.text(.18, .059,
             "One member per 31-day season. Observed starts do not show equilibrium or long-term climate skill.",
             fontsize=9, color="#4c5964")
    fig.text(.18, .038, "v0.1.19 was released with failed checks. See HISTORY.md and the validation records.",
             fontsize=9, color="#4c5964")
    fig.savefig(output(".svg"), facecolor="white")
    plt.close(fig)
    svg = output(".svg")
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
    provenance = {
        "schema": "readiesm_v022_skill_history_two_methods_v1",
        "sources_sha256": {str(path.relative_to(ROOT)): digest(path)
                           for path in (RECENT, OLDER, *HISTORY.values())},
        "six_month_onr8": dict(zip(six_labels, six_values)),
        "thirty_one_day_onr9": {f"v0.1.{v}": {"JAN": a, "JUL": b}
                                for v, a, b in zip(OLDER_VERSIONS, jan, jul)},
        "comparison_note": "Panels use different scoring periods, fields and masks. v0.1.19–v0.1.21 six-month values were recomputed on the v0.1.22 common mask. The 31-day bars are one display member per season. Initial temperature and humidity differ for some releases.",
        "svg_sha256": digest(output(".svg")),
    }
    output(".json").write_text(json.dumps(provenance, indent=2, sort_keys=True) + "\n")
    print("SKILL_HISTORY_PASS", output(".svg"))


if __name__ == "__main__":
    main()
