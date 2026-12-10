#!/usr/bin/env python3
"""Draw the two ReadyESM score series from the committed numeric record.

Usage: python docs/plot-readyesm-skill-history-expanded.py RECORD.json OUT.png OUT.pdf
Requires matplotlib and NumPy. No model output or private inputs are needed.
"""
import hashlib
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle

INK, MUTED, GRID = "#182E41", "#445C70", "#DDE5EC"
JAN, JUL = "#146A91", "#B55620"


def series(record, key, labels):
    data = record[key]
    if set(data) != set(labels):
        raise ValueError(f"{key}: unexpected version inventory")
    values = np.array([data[label] for label in labels], dtype=float)
    if not np.isfinite(values).all() or np.any(values < 0):
        raise ValueError(f"{key}: invalid error ratio")
    return values


def panel(fig, box, names, limit, ticks, reference):
    ax = fig.add_axes(box)
    ax.set_xlim(0, limit)
    ax.set_xticks(ticks)
    ax.set_ylim(len(names) - .5, -.5)
    ax.set_yticks(np.arange(len(names)), names)
    ax.set_axisbelow(True)
    ax.grid(axis="x", color=GRID, linewidth=.75)
    ax.tick_params(length=0, pad=7, colors=INK, labelsize=10.5)
    ax.tick_params(axis="x", colors=MUTED, labelsize=9.5)
    ax.axvline(reference, ls=(0, (4, 3)), color=INK, linewidth=1, zorder=3)
    return ax


def main(record_path, png, pdf):
    record = json.loads(record_path.read_text())
    if record["schema"] != "readyesm_skill_history_v4":
        raise ValueError("unexpected score record")
    recent = [f"v0.1.{i}" for i in range(19, 24)]
    early = [f"v0.1.{i}" for i in range(1, 20)]
    six = series(record, "recent_onr8", recent)
    jan = series(record, "early_jan_onr9", early)
    jul = series(record, "early_jul_onr9", early)
    typical = record["typical_cmip6_onr8"]
    if not (0 < typical < 1.3 and max(six) < 1.30 and max(*jan, *jul) < 1.5):
        raise ValueError("check axis limits before drawing")

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10.5,
                         "text.color": INK, "axes.spines.top": False,
                         "axes.spines.right": False, "axes.spines.bottom": False,
                         "axes.spines.left": False, "pdf.fonttype": 42})
    fig = plt.figure(figsize=(11.4, 13.7), facecolor="white")
    left = .125

    def label(x, y, s, size=10.5, weight="normal", color=INK, **kw):
        fig.text(x, y, s, size=size, weight=weight, color=color, va="center", **kw)

    label(.035, .966, "ReadyESM   /   Climate score history", 21, "bold")
    label(.035, .935, "Lower error ratios are better. Compare versions within each panel. The tests use different fields and periods.",
          11, color=MUTED)

    label(.035, .890, "Six-month runs", 15, "bold")
    label(.035, .866, "March–June 1993 mean fields  ·  8 fields  ·  55 CMIP6 models", 11, color=MUTED)
    label(.964, .866, f"Typical CMIP6 model (dashed)  {typical:.3f}", 10, "bold", ha="right")
    top = panel(fig, [left, .699, .829, .143], recent, 1.4, np.arange(0, 1.41, .2), typical)
    top.barh(np.arange(len(recent)), six, height=.62, color=["#59758E"] * (len(recent) - 1) + ["#087568"])
    for i, value in enumerate(six):
        top.text(value + .017, i, f"{value:.4f}", va="center", weight="bold", size=11.5)
    label(.035, .652, "Each version starts on 1 January. All bars use the same 8,482 cells at 850 hPa and 10,368 cells elsewhere.", 10, color=MUTED)

    label(.035, .608, "Separate 31-day runs", 15, "bold")
    label(.035, .583, "January and July 1993  ·  9 fields  ·  59 CMIP6 models", 11, color=MUTED)
    cols = (.826, .934)
    for x, name, color in zip(cols, ("January", "July"), (JAN, JUL)):
        fig.add_artist(Rectangle((x - .054, .577), .014, .012, transform=fig.transFigure,
                                 facecolor=color, edgecolor="none"))
        label(x - .033, .583, name, 10.5, "bold", color)
    lower = panel(fig, [left, .133, .626, .43], early, 1.5, np.arange(0, 1.51, .25), 1.)
    y = np.arange(len(early))
    for i in y[1::2]:
        lower.axhspan(i - .5, i + .5, color="#F2F6F9", zorder=-1, linewidth=0)
    for values, offset, color, x in zip((jan, jul), (-.197, .197), (JAN, JUL), cols):
        lower.barh(y + offset, values, height=.34, color=color)
        for i, value in enumerate(values):
            label(x, .133 + .43 * (1 - (i + .5) / len(early)), f"{value:.3f}",
                  10.5, "bold", color, ha="center")

    notes = [
        "The dashed line marks the CMIP6 median error for each region and field. One start per season and version.",
        "Some starting temperatures and humidities differ. v0.1.16 used v0.1.15 code with the solar-distance correction on.",
        "v0.1.19 was released with failed energy and sea-ice checks. These short runs do not measure long-term climate skill.",
    ]
    for i, text in enumerate(notes):
        label(.035, .077 - i * .022, text, 10, color=MUTED)
    fig.savefig(png, dpi=180)
    fig.savefig(pdf, metadata={"CreationDate": None, "ModDate": None, "Title": "ReadyESM climate score history"})
    plt.close(fig)
    for path in (png, pdf):
        print(hashlib.sha256(path.read_bytes()).hexdigest(), path.name)


if __name__ == "__main__":
    if len(sys.argv) != 4:
        raise SystemExit(__doc__)
    main(*(Path(arg) for arg in sys.argv[1:]))
