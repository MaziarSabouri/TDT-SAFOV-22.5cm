"""Rebuild figures/violin_selected.pdf with one colour + legend per protocol.

Reads only the four protocols' per-patient errors straight from the no-prior
results tree, so it does NOT refit anything and does not need safov_paper_analysis.
    python3 make_violin.py
"""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

ROOT = os.path.expanduser("~/Projects/PyCNO/TDT-SAFOV-22.5cm")
TREE = f"{ROOT}/cgn_results_SAFOV_noprior"
TRACER = "⁶⁸Ga-PSMA-617 and ¹⁷⁷Lu-PSMA-617"
FIGDIR = "figures"
REGIONS = ["Kidney", "SG", "TumorRest", "Tumor1"]
RLABEL = {"Kidney": "Kidneys", "SG": "Salivary glands",
          "TumorRest": "Remaining tumour burden", "Tumor1": "Primary tumour"}
CLIN_DT = "42"

# categorical slots 1-4 (validated, adjacent pairlist) - one per protocol
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600"]
YMIN, YMAX = -100, 150     # nothing falls below YMIN; counts above YMAX are annotated

N = json.load(open("numbers22.json"))
TAGS = N["violin_order"]
LEG = {                                  # short, self-contained legend text
    "selected":          "recommended: 1 pass 0-6 min + routine 60-75 min + delayed 6.25 h",
    "selected_dyn_only": "best without a delayed pass: 1 pass 60-66 min",
    "docx_6pass_D":      "previous proposal: 6 passes 0-36 min + delayed 6.1 h",
    "selected_armA":     "best without the routine pass: 5 passes 0-30 min + delayed 8.0 h",
}

def per_patient(key):
    mode, prot = key
    out = {}
    with open(f"{TREE}/{mode}/{TRACER}/{prot}/dosimetry_scenarios.jsonl") as f:
        for line in f:
            r = json.loads(line)
            out[r["patient_idx"]] = r["rel_error_by_scenario_%"]["clinical"][CLIN_DT]
    ids = sorted(out)
    return {g: np.array([out[i][g] for i in ids]) for g in REGIONS}, len(ids)

data, npat = {}, None
for t in TAGS:
    data[t], npat = per_patient(tuple(N[t]["key"]))

fig, ax = plt.subplots(figsize=(7.6, 3.6))
step = len(TAGS) + 1
pos, labs = [], []
for i, r in enumerate(REGIONS):
    for j, t in enumerate(TAGS):
        v = ax.violinplot(data[t][r], positions=[i * step + j], widths=0.82,
                          showmedians=True, showextrema=False)
        for b in v["bodies"]:
            b.set_facecolor(SERIES[j]); b.set_alpha(0.38)
            b.set_edgecolor(SERIES[j]); b.set_linewidth(1.1)
        v["cmedians"].set_color(SERIES[j]); v["cmedians"].set_linewidth(1.6)
        n_hi = int((data[t][r] > YMAX).sum())
        if n_hi:
            ax.annotate(f"{n_hi}\u2191", xy=(i * step + j, YMAX), xytext=(0, 2),
                        textcoords="offset points", ha="center", va="bottom",
                        fontsize=6.4, color=SERIES[j], clip_on=False)
    pos.append(i * step + (len(TAGS) - 1) / 2); labs.append(RLABEL[r])

ax.axhline(0, color="#999999", lw=0.8)
ax.set_xticks(pos); ax.set_xticklabels(labs, fontsize=8.5, color="#191919")
ax.set_ylabel("relative error (%), clinical scenario at 42 d", fontsize=8, color="#666666")
ax.set_ylim(YMIN, YMAX)
ax.grid(axis="y", color="#e6e6e6", lw=0.8)
ax.set_axisbelow(True)
ax.spines[["top", "right"]].set_visible(False)
ax.spines[["left", "bottom"]].set_color("#999999")
ax.tick_params(colors="#666666", labelsize=8)
ax.legend(handles=[Patch(facecolor=SERIES[j], alpha=0.38, edgecolor=SERIES[j], label=LEG[t])
                   for j, t in enumerate(TAGS)],
          fontsize=7.2, frameon=False, loc="upper left",
          bbox_to_anchor=(0, 1.34), ncol=1, handlelength=1.4,
          labelcolor="#191919")
fig.tight_layout()
fig.savefig(f"{FIGDIR}/violin_selected.pdf", bbox_inches="tight")
print(f"wrote {FIGDIR}/violin_selected.pdf  ({npat} patients, {len(TAGS)} protocols)")
for j, t in enumerate(TAGS):
    print(f"  {SERIES[j]}  {t:18s} {N[t]['protocol']:16s} {LEG[t]}")
