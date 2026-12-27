"""SNMMI / LinkedIn figure: accuracy of the four protocols of the abstract's table.

Encoding notes
--------------
The quantity is a RATIO (predicted / true dose): bounded at 0 below, unbounded
above. On a linear relative-error axis it is asymmetric by construction, which
is why the earlier violin version looked squashed at the bottom and had to be
truncated at the top. Plotted as fold-change on a log2 axis it is symmetric,
needs no truncation, and the (excellent) central tendency becomes visible.

median dot + thick IQR bar + thin 10-90% whisker, 4 region panels, 4 protocols.
Writes PNG (300 dpi) and PDF.
    python3 make_abstract_figure.py
"""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = os.path.expanduser("~/Projects/PyCNO/TDT-SAFOV-22.5cm")
TREE = f"{ROOT}/cgn_results_SAFOV_noprior"
TRACER = "⁶⁸Ga-PSMA-617 and ¹⁷⁷Lu-PSMA-617"
CLIN_DT = "42"
REGIONS = ["Kidney", "SG", "TumorRest", "Tumor1"]
RLABEL = {"Kidney": "Kidneys", "SG": "Salivary glands",
          "TumorRest": "Remaining tumor burden", "Tumor1": "Primary tumor"}
PROTOCOLS = [
    (("dyn",      "soc"),             "1  Routine static scan only"),
    (("dyn+late", "soc_D"),           "2  + delayed pass at 6.25 h"),
    (("dyn+late", "p01_6min_soc_D"),  "3  + one 6-min pass at injection"),
    (("dyn+late", "p10_60min_soc_D"), "4  + ten 6-min passes (0-60 min)"),
]
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600"]
TEXT, MUTED, GRID = "#191919", "#666666", "#e6e6e6"

def per_patient(key):
    mode, prot = key
    out = {}
    with open(f"{TREE}/{mode}/{TRACER}/{prot}/dosimetry_scenarios.jsonl") as f:
        for line in f:
            r = json.loads(line)
            out[r["patient_idx"]] = r["rel_error_by_scenario_%"]["clinical"][CLIN_DT]
    ids = sorted(out)
    # relative error (%) -> fold change (predicted / true)
    return {g: 1.0 + np.array([out[i][g] for i in ids]) / 100.0 for g in REGIONS}, len(ids)

data, npat = [], None
for key, _ in PROTOCOLS:
    d, npat = per_patient(key); data.append(d)

fig, axs = plt.subplots(1, 4, figsize=(11.0, 2.9), sharey=True)
fig.subplots_adjust(left=0.195, right=0.995, top=0.82, bottom=0.33, wspace=0.11)
TICKS = [0.25, 0.5, 1, 2, 4]
for ax, r in zip(axs, REGIONS):
    ax.axvspan(0.8, 1.25, color="#f3f6fa", zorder=0)          # +/-25% band
    ax.axvline(1.0, color="#9c9c9c", lw=1.0, zorder=1)
    for j in range(len(PROTOCOLS)):
        v = data[j][r]
        y = len(PROTOCOLS) - 1 - j
        lo, q1, med, q3, hi = np.percentile(v, [10, 25, 50, 75, 90])
        ax.plot([lo, hi], [y, y], color=SERIES[j], lw=1.3, solid_capstyle="round", zorder=2)
        ax.plot([q1, q3], [y, y], color=SERIES[j], lw=4.2, solid_capstyle="round", zorder=3)
        ax.plot([med], [y], "o", ms=7, color=SERIES[j],
                markeredgecolor="white", markeredgewidth=1.6, zorder=4)
    ax.set_xscale("log", base=2)
    ax.set_xlim(0.22, 4.6)
    ax.set_xticks(TICKS); ax.set_xticklabels([f"{t:g}\u00d7" for t in TICKS])
    ax.set_ylim(-0.7, len(PROTOCOLS) - 0.3)
    ax.set_title(RLABEL[r], fontsize=9.5, color=TEXT, pad=8)
    ax.grid(axis="x", color=GRID, lw=0.7, zorder=0)
    ax.set_axisbelow(True)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.spines["bottom"].set_color("#999999")
    ax.tick_params(colors=MUTED, labelsize=8, length=3)
    ax.tick_params(axis="y", length=0)

axs[0].set_yticks(range(len(PROTOCOLS)))
axs[0].set_yticklabels([lab for _, lab in PROTOCOLS][::-1], fontsize=8.6, color=TEXT)
axs[0].annotate("shaded: within \u00b125%", xy=(1.30, len(PROTOCOLS) - 0.42),
                ha="left", va="center", fontsize=7, color="#8aa4c0", clip_on=False)
fig.text(0.595, 0.145, "predicted / true absorbed dose      1\u00d7 = exact      log scale",
         ha="center", fontsize=8.8, color=MUTED)
fig.legend(handles=[Line2D([0], [0], color="#191919", lw=4.2, label="interquartile range"),
                    Line2D([0], [0], color="#191919", lw=1.3, label="10th-90th percentile"),
                    Line2D([0], [0], marker="o", ms=7, color="w", markerfacecolor="#191919",
                           markeredgecolor="white", markeredgewidth=1.6, label="median")],
           fontsize=7.6, frameon=False, ncol=3, loc="lower center",
           bbox_to_anchor=(0.595, 0.0), labelcolor=TEXT, handlelength=1.8, columnspacing=2.0)
for ext, kw in (("png", {"dpi": 300}), ("pdf", {})):
    fig.savefig(f"figures/abstract_accuracy.{ext}", bbox_inches="tight", **kw)
print(f"wrote figures/abstract_accuracy.png and .pdf  ({npat} patients)")
for j, (key, lab) in enumerate(PROTOCOLS):
    s = "  ".join(f"{r}:{np.median(data[j][r]):.2f}x" for r in REGIONS)
    print(f"  {lab:34s} median fold  {s}")
