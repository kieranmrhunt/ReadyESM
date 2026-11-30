#!/usr/bin/env python3
"""Redraw the expanded ReadyESM score chart from its committed numeric record.

Usage: python docs/plot-readyesm-skill-history-expanded.py RECORD.json OUT.png OUT.pdf
The record carries source hashes; original source records are in the development archive.
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main(record_path: Path, png: Path, pdf: Path) -> None:
    record = json.loads(record_path.read_text())
    if record.get("schema") != "readyesm_skill_history_v024_v2":
        raise ValueError("unexpected score record")
    recent_labels = [f"v0.1.{i}" for i in range(19, 23)]
    labels = [f"v0.1.{i}" for i in range(1, 20) if i != 16]
    if (set(record["recent_onr8"]) != set(recent_labels) or
            set(record["early_jan_onr9"]) != set(labels) or
            set(record["early_jul_onr9"]) != set(labels)):
        raise ValueError("version inventory differs")
    recent_values = [record["recent_onr8"][label] for label in recent_labels]
    jan_values = [record["early_jan_onr9"][label] for label in labels]
    jul_values = [record["early_jul_onr9"][label] for label in labels]
    cmip = record["typical_cmip6_onr8"]
    if not all(np.isfinite([*recent_values, *jan_values, *jul_values, cmip])):
        raise ValueError("nonfinite score")

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig = plt.figure(figsize=(12.8, 13.2), facecolor="white")
    gs = fig.add_gridspec(2, 1, left=.16, right=.93, top=.88, bottom=.15,
                          height_ratios=[1, 3.3], hspace=.24)
    ax = fig.add_subplot(gs[0])
    y = np.arange(4)
    ax.barh(y, recent_values, height=.62,
            color=["#64748b", "#087e8b", "#7951a8", "#b4553f"])
    ax.set_yticks(y, recent_labels)
    ax.invert_yaxis()
    ax.axvline(cmip, color="#56616d", ls="--", lw=1.1)
    ax.set_xlim(0, 1.36)
    ax.set_xlabel("Eight-field error ratio · lower is better")
    ax.set_title("Six-month runs · March–June 1993 scored", loc="left", weight="bold")
    for i, value in enumerate(recent_values):
        ax.text(value + .02, i, f"{value:.2f}", va="center", weight="bold")
    ax.grid(axis="x", color="#e7eaee", lw=.7)
    ax.set_axisbelow(True)

    ax = fig.add_subplot(gs[1])
    y = np.arange(len(labels))
    ax.barh(y - .19, jan_values, height=.36, color="#327f9d", label="January")
    ax.barh(y + .19, jul_values, height=.36, color="#d28a4b", label="July")
    ax.set_yticks(y, labels)
    ax.invert_yaxis()
    ax.axvline(1, color="#56616d", ls="--", lw=1.1)
    ax.set_xlim(0, max(1.52, max(jan_values + jul_values) * 1.12))
    ax.set_xlabel("Nine-field error ratio · lower is better")
    ax.set_title("Earlier versions · separate 31-day observed-start scores", loc="left", weight="bold")
    ax.legend(loc="upper right", frameon=False, ncol=2)
    ax.grid(axis="x", color="#e7eaee", lw=.7)
    ax.set_axisbelow(True)
    ax.tick_params(axis="y", length=0)

    fig.text(.5, .975, "ReadyESM climate score history", ha="center", va="top",
             fontsize=20, weight="bold", color="#24323c")
    fig.text(.5, .939,
             "Two test methods are shown separately; scores across panels are not directly comparable.",
             ha="center", fontsize=11, color="#526174")
    fig.text(.16, .11,
             f"v0.1.19–22: one run each, 55 CMIP6 models; old values recalculated on a common mask. Dashed: typical model {cmip:.2f}.",
             fontsize=9, color="#526174")
    fig.text(.16, .09,
             "v0.1.1–19: 31-day January/July runs, nine fields, 59-model cohort. Some initial temperature/humidity states differ.",
             fontsize=9, color="#526174")
    fig.text(.16, .07,
             "v0.1.16 omitted: its standard run stopped at the first step; the archived score is a solar-on proxy.",
             fontsize=9, color="#526174")
    fig.text(.16, .05,
             "Observed starts and short windows measure near-term agreement, not long-term climate skill or equilibrium.",
             fontsize=9, color="#526174")
    fig.text(.16, .03,
             "v0.1.19 was released with failed checks; see HISTORY.md and the validation records.",
             fontsize=9, color="#526174")
    fig.savefig(png, dpi=180, facecolor="white")
    fig.savefig(pdf, facecolor="white")
    plt.close(fig)
    print("READYESM_EXPANDED_SKILL_FIGURE_PASS", hashlib.sha256(png.read_bytes()).hexdigest())


if __name__ == "__main__":
    if len(sys.argv) != 4:
        raise SystemExit(__doc__)
    main(*(Path(arg) for arg in sys.argv[1:]))
