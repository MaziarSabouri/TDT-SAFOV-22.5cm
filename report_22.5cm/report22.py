"""All numbers for the revised 22.5-cm protocol report.

Uses the project's own loader and selection rule (safov_paper_analysis).
Set TDT_FIT_PRIOR=0 for the no-prior tree (the basis of the document).
Writes numbers.json + a number->source map.
"""
import os, sys, json
sys.path.insert(0, os.path.expanduser("~/Projects/PyCNO/TDT-SAFOV-22.5cm"))
os.environ.setdefault("SAFOV_ANALYSIS_ARMS", "A,B,C,D")
import numpy as np
import safov_paper_analysis as pa
import safov_config as scfg
from scipy.stats import wilcoxon

T = pa.TRACERS[1][0]
REGIONS = pa.REGIONS                      # Kidney, SG, TumorRest, Tumor1
ALL = REGIONS + ["RedMarrow"]
CLIN_DT = 42
OUT = {}

print(f"# root: {pa.SAFOV_ROOT}")
E = pa.load("SAFOV", T)
print(f"# protocols: {len(E)}")

# attach the scenario errors (as safov_clinical_analysis.load_all does, 68Ga only)
for k, d in E.items():
    folder = pa.SAFOV_ROOT / k[0] / T / k[1]
    sc = {int(r["patient_idx"]): r["rel_error_by_scenario_%"]
          for r in map(json.loads, (folder / "dosimetry_scenarios.jsonl").open())}
    p = d["patients"]
    d["sre"] = {"measurement": {0: {r: d["re0"][r] for r in REGIONS}},
                "fixed": {dt: {r: d["re"][dt][r] for r in REGIONS} for dt in d["dts"]}}
    for scen in ("growth", "clinical"):
        d["sre"][scen] = {int(dt): {r: np.array([sc[q][scen][dt][r] for q in p]) for r in REGIONS}
                          for dt in sc[p[0]][scen]}

def clin(k, dt=CLIN_DT):
    return E[k]["sre"]["clinical"][dt]

def stats(k, dt=CLIN_DT):
    re = clin(k, dt)
    return {r: {"mape": float(np.abs(re[r]).mean()),
                "median": float(np.median(re[r])),
                "q1": float(np.percentile(re[r], 25)),
                "q3": float(np.percentile(re[r], 75))} for r in REGIONS}

def label(k):
    d = E[k]
    bits = []
    if d["n_passes"]:
        s = d["start_min"]
        bits.append(f"{d['n_passes']} pass{'es' if d['n_passes']>1 else ''} "
                    f"({s:.0f}-{s+d['dur']:.0f} min)")
    if d["soc"]:
        bits.append(f"SoC pass {scfg.SOC_START_MIN:.0f}-{scfg.SOC_START_MIN+15:.0f} min")
    if d["late_h"] is not None:
        bits.append(f"delayed {d['late_h']:.2f} h")
    return " + ".join(bits) + (f" [{d['criteria']}]" if d["criteria"] else "")

def dump(k, tag):
    d = E[k]
    s = stats(k)
    OUT[tag] = {"key": list(k), "protocol": k[1], "mode": k[0], "arm": d["arm"],
                "n_passes": d["n_passes"], "dyn_min": d["dur"], "start_min": d["start_min"],
                "soc": d["soc"], "late_h": d["late_h"], "criteria": d["criteria"],
                "label": label(k),
                "mape_measurement": {r: d["mape"][r] for r in ALL},
                "clinical42": s}
    print(f"\n[{tag}] {k[1]} ({k[0]}) = {label(k)}")
    print("   meas MAPE : " + "  ".join(f"{r}={d['mape'][r]:.1f}" for r in ALL))
    print("   clin42    : " + "  ".join(f"{r}={s[r]['mape']:.1f}" for r in REGIONS))
    print("   clin42 med: " + "  ".join(f"{r}={s[r]['median']:.1f}[{s[r]['q1']:.1f},{s[r]['q3']:.1f}]"
                                        for r in REGIONS))
    return k

# ── 1. Selection, all arms ───────────────────────────────────────────────────
sel, ties, log = pa.rank(E)
OUT["selection_log"] = [{"region": r, "best": list(b), "n_dropped": len(dr),
                         "dropped_modes": {m: sum(1 for k in dr if k[0] == m)
                                           for m in ("dyn", "dyn+late")}} for r, b, dr in log]
OUT["n_protocols"] = len(E)
OUT["n_ties"] = len(ties)
print("\n=== SELECTION (measurement error, delta=5, all arms A-D)")
for r, b, dr in log:
    print(f"   {r}: best={b[1]} dropped={len(dr)} "
          f"(dyn {sum(1 for k in dr if k[0]=='dyn')}, dyn+late {sum(1 for k in dr if k[0]=='dyn+late')})")
print(f"   ties: {len(ties)}   selected: {sel[1]}")
dump(sel, "selected")
OUT["ties_top"] = [{"protocol": k[1], "mode": k[0], "arm": E[k]["arm"], "label": label(k),
                    "dyn_min": E[k]["dur"]} for k in ties[:15]]

# ── 2. Selection restricted to arm A (the docx design) ───────────────────────
selA, tiesA, _ = pa.rank(E, keys=[k for k in E if E[k]["arm"] == "A"])
dump(selA, "selected_armA")
OUT["n_ties_armA"] = len(tiesA)

# ── 3. Best without a delayed pass ───────────────────────────────────────────
selDyn, tiesDyn, _ = pa.rank(E, keys=[k for k in E if k[0] == "dyn"])
dump(selDyn, "selected_dyn_only")
OUT["n_ties_dyn_only"] = len(tiesDyn)

# ── 4. Named comparators ─────────────────────────────────────────────────────
for tag, name in [("docx_6pass_dyn", "p06_36min"), ("soc_only_dyn", "soc"),
                  ("armB_soc_D", "soc_D"), ("armB_soc_AL", "soc_A_L"),
                  ("armC_1pass_soc_D", "p01_6min_soc_D"), ("armC_6pass_soc_D", "p06_36min_soc_D")]:
    for mode in ("dyn", "dyn+late"):
        if (mode, name) in E:
            dump((mode, name), tag)
            break
for k in sorted(E):
    if k[1].startswith("p06_36min") and k[0] == "dyn+late":
        dump(k, "docx_6pass_" + k[1].split("36min_")[1])

# ── 5. Gain from the delayed pass, paired, for the selected base ─────────────
def paired(ka, kb, dt=CLIN_DT):
    """|e_a| - |e_b| per region (negative favours a)."""
    out = {}
    for r in REGIONS:
        a = np.abs(clin(ka, dt)[r]); b = np.abs(clin(kb, dt)[r])
        d = a - b
        out[r] = {"mape_a": float(a.mean()), "mape_b": float(b.mean()),
                  "diff": float(d.mean()),
                  "p": float(wilcoxon(a, b).pvalue) if np.any(d != 0) else 1.0}
    return out

base_of = {}
for k in E:
    if k[0] == "dyn+late":
        b = ("dyn", E[k]["protocol"].rsplit("_", 1)[0])
        for cand in (("dyn", k[1].replace("_A_L", "").replace("_D", "").replace("_A", "").replace("_L", "")),):
            if cand in E:
                base_of[k] = cand
if sel in base_of:
    OUT["late_gain_selected"] = paired(base_of[sel], sel)
    print(f"\n=== GAIN from the delayed pass: {base_of[sel][1]} -> {sel[1]} (clinical 42 d)")
    for r, v in OUT["late_gain_selected"].items():
        print(f"   {r}: {v['mape_a']:.1f} -> {v['mape_b']:.1f}  ({v['diff']:+.1f}, p={v['p']:.3g})")
if ("dyn", "p06_36min") in E and ("dyn+late", "p06_36min_D") in E:
    OUT["late_gain_6pass_D"] = paired(("dyn", "p06_36min"), ("dyn+late", "p06_36min_D"))
    print(f"\n=== GAIN, docx 6-pass arm A: p06_36min -> p06_36min_D")
    for r, v in OUT["late_gain_6pass_D"].items():
        print(f"   {r}: {v['mape_a']:.1f} -> {v['mape_b']:.1f}  ({v['diff']:+.1f}, p={v['p']:.3g})")

# ── 6. Interval, selected protocol ───────────────────────────────────────────
dts = sorted(E[sel]["sre"]["clinical"])
OUT["interval_selected"] = {int(dt): {r: float(np.abs(clin(sel, dt)[r]).mean()) for r in REGIONS}
                            for dt in dts}
print("\n=== INTERVAL (selected, clinical scenario)")
print("   dt  " + "  ".join(f"{r:>10s}" for r in REGIONS))
for dt in dts:
    print(f"   {dt:>3d} " + "  ".join(f"{OUT['interval_selected'][int(dt)][r]:>10.1f}" for r in REGIONS))
for dt in dts:
    if dt == 0: continue
    OUT.setdefault("interval_p", {})[int(dt)] = {
        r: float(wilcoxon(np.abs(clin(sel, dt)[r]), np.abs(clin(sel, 0)[r])).pvalue) for r in REGIONS}

# ── 7. MAPE vs passes, arm A and arm C (with and without the SoC pass) ───────
OUT["passes"] = {}
for arm in ("A", "B", "C", "D"):
    rows = {}
    for k in sorted(E):
        d = E[k]
        if d["arm"] != arm: continue
        rows[f"{k[0]}|{k[1]}"] = {"n_passes": d["n_passes"], "dyn_min": d["dur"],
                                  "start_min": d["start_min"], "soc": d["soc"],
                                  "late_h": d["late_h"], "criteria": d["criteria"],
                                  "clinical42": {r: float(np.abs(clin(k)[r]).mean()) for r in REGIONS},
                                  "meas": {r: d["mape"][r] for r in ALL}}
    OUT["passes"][arm] = rows

# ── 8. Arm D: does a later start of the dynamic block help? ─────────────────
# Fair comparison: same structure (N passes + delayed pass, D criterion), t0 varied.
# t0 = 0 is arm A, so the series is directly comparable.
def pick(n, t0, crit="D", late=True):
    for k in E:
        d = E[k]
        if d["n_passes"] != n or abs(d["start_min"] - t0) > 1e-6 or d["soc"]:
            continue
        if late and k[0] != "dyn+late": continue
        if not late and k[0] != "dyn": continue
        if late and crit not in d["criteria"].split(","): continue
        return k
    return None

OUT["armD_grid"] = {}
print("\n=== ARM D: N passes + delayed pass (D criterion), start t0 varied")
print("     t0 " + "  ".join(f"{pa.LABEL[r][:9]:>9s}" for r in REGIONS) + "   late_h  protocol")
for n in (1, 3, 6):
    OUT["armD_grid"][n] = {}
    print(f"   -- {n} pass(es) --")
    for t0 in [0] + sorted({int(E[k]["start_min"]) for k in E if E[k]["arm"] == "D"}):
        k = pick(n, t0)
        if k is None: continue
        s_ = stats(k)
        OUT["armD_grid"][n][t0] = {"protocol": k[1], "late_h": E[k]["late_h"],
                                   "dyn_min": E[k]["dur"],
                                   "clinical42": {r: s_[r]["mape"] for r in REGIONS},
                                   "meas": {r: E[k]["mape"][r] for r in ALL}}
        print(f"   {t0:>6d} " + "  ".join(f"{s_[r]['mape']:>9.1f}" for r in REGIONS)
              + f"   {E[k]['late_h']:>5.2f}  {k[1]}")

# best arm-D protocol overall, by the selection rule
kD = [k for k in E if E[k]["arm"] == "D"]
selD, tiesD, _ = pa.rank(E, keys=kD)
dump(selD, "selected_armD")
OUT["n_ties_armD"] = len(tiesD)

# best arm-B / arm-C protocol overall
for arm, tag in (("B", "selected_armB"), ("C", "selected_armC")):
    ks = [k for k in E if E[k]["arm"] == arm]
    sa, ta, _ = pa.rank(E, keys=ks)
    dump(sa, tag)
    OUT["n_ties_" + tag] = len(ta)

# ── 8b. Power: detecting the gain from the delayed pass, by sample size ─────
# As described in the Dec-14 document: resample patients with replacement from
# the 300 paired absolute errors and apply the paired Wilcoxon test at p < 0.05.
RNG = np.random.default_rng(20261217)
N_BOOT_POWER = 2000
N_GRID = (20, 30, 50, 100, 150, 200, 300)

def power_curve(k_no, k_yes, dt=CLIN_DT):
    out = {}
    for r in REGIONS:
        a = np.abs(clin(k_no, dt)[r]); b = np.abs(clin(k_yes, dt)[r])
        d = a - b
        row = {}
        for n in N_GRID:
            idx = RNG.integers(0, len(d), (N_BOOT_POWER, n))
            hit = 0
            for s_ in d[idx]:
                if np.any(s_ != 0) and wilcoxon(s_).pvalue < 0.05 and s_.mean() > 0:
                    hit += 1
            row[n] = hit / N_BOOT_POWER
        out[r] = row
    return out

if sel in base_of:
    OUT["power_selected"] = {"no_delay": base_of[sel][1], "with_delay": sel[1],
                             "curve": power_curve(base_of[sel], sel)}
    print(f"\n=== POWER to detect the delayed-pass gain ({base_of[sel][1]} vs {sel[1]})")
    print("     n  " + "  ".join(f"{pa.LABEL[r][:9]:>9s}" for r in REGIONS))
    for n in N_GRID:
        print(f"   {n:>4d}  " + "  ".join(
            f"{100*OUT['power_selected']['curve'][r][n]:>8.0f}%" for r in REGIONS))

# ── 9. Figures ───────────────────────────────────────────────────────────────
if os.environ.get("SKIP_FIGS"):
    json.dump(OUT, open(os.environ.get("OUT_JSON", "numbers22.json"), "w"), indent=1)
    print("# wrote", os.environ.get("OUT_JSON", "numbers22.json"), "(figures skipped)")
    raise SystemExit(0)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
FIGDIR = os.path.expanduser("~/Projects/PyCNO/TDT-SAFOV-22.5cm/report_22.5cm/figures")
os.makedirs(FIGDIR, exist_ok=True)
C = {"Kidney": "#257de0", "SG": "#f47230", "TumorRest": "#00b894", "Tumor1": "#f2a600"}

def style(ax):
    ax.grid(axis="y", color="#e6e6e6", lw=0.8)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#999999")
    ax.tick_params(colors="#666666", labelsize=8)

# Fig 1: MAPE vs passes, arm A and arm C, with and without the delayed pass
fig, axs = plt.subplots(1, 4, figsize=(13, 3.1), sharex=True)
for ax, r in zip(axs, REGIONS):
    for arm, ls, lab in (("A", "-", "from injection"), ("C", "--", "+ SoC pass")):
        for mode, mk, m_lab in (("dyn", "o", "no delayed pass"), ("dyn+late", "s", "with delayed pass")):
            xs, ys = [], []
            for key, v in sorted(OUT["passes"][arm].items(), key=lambda kv: kv[1]["n_passes"]):
                if not key.startswith(mode + "|"): continue
                if mode == "dyn+late" and "_D" not in key: continue
                xs.append(v["n_passes"]); ys.append(v["clinical42"][r])
            if xs:
                ax.plot(xs, ys, ls, marker=mk, ms=3.5, lw=1.3,
                        color=C[r], alpha=1.0 if mode == "dyn+late" else 0.45,
                        label=f"{lab}, {m_lab}")
    ax.set_title(pa.LABEL[r], fontsize=9, color="#191919")
    ax.set_xlabel("dynamic passes", fontsize=8, color="#666666")
    style(ax)
axs[0].set_ylabel("MAPE (%), clinical 42 d", fontsize=8, color="#666666")
axs[0].legend(fontsize=6, frameon=False)
fig.tight_layout(); fig.savefig(f"{FIGDIR}/mape_vs_passes.pdf"); plt.close(fig)

# Fig 2: arm D, MAPE vs start time of the dynamic block
fig, ax = plt.subplots(figsize=(5.2, 3.2))
xs = sorted(OUT["armD_grid"][1])
for r in REGIONS:
    ax.plot(xs, [OUT["armD_grid"][1][t]["clinical42"][r] for t in xs], "-o", ms=3.5, lw=1.3,
            color=C[r], label=pa.LABEL[r])
ax.set_title("1 pass + delayed pass (D), start varied", fontsize=9, color="#191919")
for r in REGIONS:
    ax.axhline(OUT["selected"]["clinical42"][r]["mape"], color=C[r], lw=0.8, ls=":", alpha=0.7)
ax.set_xlabel("start of the dynamic block (min p.i.)", fontsize=8, color="#666666")
ax.set_ylabel("MAPE (%), clinical 42 d", fontsize=8, color="#666666")
ax.legend(fontsize=7, frameon=False); style(ax)
fig.tight_layout(); fig.savefig(f"{FIGDIR}/armD_start.pdf"); plt.close(fig)

# Fig 3: optimal delayed start vs passes (design stage, 168-h profiles)
import pandas as pd
lw = pd.read_csv(os.path.expanduser(
    "~/Projects/PyCNO/TDT-SAFOV-22.5cm/results_late_window_SAFOV/late_window_selections.csv"))
fig, ax = plt.subplots(figsize=(5.2, 3.2))
for crit, col in (("D", "#257de0"), ("A", "#f47230"), ("L", "#00b894")):
    sub = lw[lw.criterion == crit].sort_values("n_passes")
    ax.plot(sub.n_passes, sub.main_start_h, "-o", ms=3.5, lw=1.3, color=col, label=f"{crit}-optimal")
ax.axhline(float(lw.main_window_max_h.iloc[0]), color="#999999", ls="--", lw=1,
           label="search limit (10 half-lives)")
ax.set_xlabel("dynamic passes", fontsize=8, color="#666666")
ax.set_ylabel("optimal delayed-pass start (h p.i.)", fontsize=8, color="#666666")
ax.legend(fontsize=7, frameon=False); style(ax)
fig.tight_layout(); fig.savefig(f"{FIGDIR}/late_start.pdf"); plt.close(fig)

# Fig 4: per-patient relative error, selected vs comparators
fig, ax = plt.subplots(figsize=(7.2, 3.2))
cmp_tags = [t for t in ("selected", "selected_dyn_only", "docx_6pass_D", "selected_armA") if t in OUT]
pos, labs = [], []
for i, r in enumerate(REGIONS):
    for j, tag in enumerate(cmp_tags):
        k = tuple(OUT[tag]["key"])
        v = ax.violinplot(clin(k)[r], positions=[i * (len(cmp_tags) + 1) + j], widths=0.8,
                          showmedians=True, showextrema=False)
        for b in v["bodies"]:
            b.set_facecolor(C[r]); b.set_alpha(0.25 + 0.2 * j); b.set_edgecolor("none")
        v["cmedians"].set_color(C[r])
    pos.append(i * (len(cmp_tags) + 1) + (len(cmp_tags) - 1) / 2); labs.append(pa.LABEL[r])
ax.axhline(0, color="#999999", lw=0.8)
ax.set_xticks(pos); ax.set_xticklabels(labs, fontsize=8, color="#191919")
ax.set_ylabel("relative error (%), clinical 42 d", fontsize=8, color="#666666")
ax.set_ylim(-100, 150); style(ax)
fig.tight_layout(); fig.savefig(f"{FIGDIR}/violin_selected.pdf"); plt.close(fig)
OUT["violin_order"] = cmp_tags

json.dump(OUT, open(os.environ.get("OUT_JSON", "numbers22.json"), "w"), indent=1)
print("\n# wrote numbers22.json and figures to", FIGDIR)
