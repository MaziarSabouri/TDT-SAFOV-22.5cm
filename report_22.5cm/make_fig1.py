"""Regenerate Figure 1 from numbers22.json (no refitting needed)."""
import os, json
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
N = json.load(open(f"{HERE}/numbers22.json"))
R = ["Kidney", "SG", "TumorRest", "Tumor1"]
LAB = {"Kidney": "Kidneys", "SG": "Salivary glands",
       "TumorRest": "RTB", "Tumor1": "Primary tumour"}
C = {"Kidney": "#257de0", "SG": "#f47230", "TumorRest": "#00b894", "Tumor1": "#f2a600"}
YLIM = {"Tumor1": (40, 130)}          # one dynamic-only point lies off scale
off = []

def style(ax):
    ax.grid(axis="y", color="#e6e6e6", lw=0.8)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#999999")
    ax.tick_params(colors="#666666", labelsize=8)

fig, axs = plt.subplots(1, 4, figsize=(13, 2.9))
for ax, r in zip(axs, R):
    for arm, ls, lab in (("A", "-", "from injection"), ("C", "--", "+ routine pass")):
        for mode, mk, ml in (("dyn", "o", "no delayed pass"), ("dyn+late", "s", "with delayed pass")):
            xs, ys = [], []
            for key, v in sorted(N["passes"][arm].items(), key=lambda kv: kv[1]["n_passes"]):
                if not key.startswith(mode + "|"): continue
                if mode == "dyn+late" and "D" not in v["criteria"].split(","): continue
                xs.append(v["n_passes"]); ys.append(v["clinical42"][r])
            if not xs: continue
            lo, hi = YLIM.get(r, (None, None))
            if hi is not None:
                for x, y in zip(xs, ys):
                    if y > hi: off.append((LAB[r], lab, ml, x, y))
            ax.plot(xs, ys, ls, marker=mk, ms=3.5, lw=1.3, color=C[r],
                    alpha=1.0 if mode == "dyn+late" else 0.45, label=f"{lab}, {ml}")
    if r in YLIM: ax.set_ylim(*YLIM[r])
    ax.set_title(LAB[r], fontsize=9, color="#191919")
    ax.set_xlabel("dynamic passes", fontsize=8, color="#666666")
    style(ax)
axs[0].set_ylabel("MAPE (%), clinical 42 d", fontsize=8, color="#666666")
axs[0].legend(fontsize=6, frameon=False)
fig.tight_layout()
fig.savefig(f"{HERE}/figures/mape_vs_passes.pdf")
print("off-scale points:", off)
