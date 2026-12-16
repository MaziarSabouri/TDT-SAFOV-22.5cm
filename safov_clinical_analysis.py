"""Clinical scenario: tables, numbers and figures (run after safov_gt_scenarios.py).

Protocols are selected exactly as in safov_paper_analysis.py, i.e. on the
measurement error alone (ΔT = 0, standard ground truth, δ = 5).  Their errors are
then reported under the alternative ground truths of safov_gt_scenarios.py:

  measurement : ΔT = 0, standard ground truth              (selection basis)
  fixed       : fixed tumour growth (94 d), no jitter     (previous interval analysis)
  growth      : uncertain growth (site pattern, ln-SD 0.7)
  clinical    : uncertain growth + biological change of the 10 fitted parameters

Main interval: ΔT = 42 d (CLIN_DT).

Outputs (TDT-SAFOV-PAPER/tables, TDT-SAFOV-PAPER/figures, paper_analysis):
  main_selected_clinical.tex           best dyn / best dyn+late, clinical ΔT = 42 d
  supp_mape_clinical_<t>.tex           all protocols, clinical ΔT = 42 d
  supp_scenarios.tex                   selected protocols, four scenarios at 42 d
  supp_interval_clinical.tex           selected protocols, clinical, ΔT = 0 … 84 d
  supp_selected_summary_clinical.tex   median RE (IQR), |error| Gy, clinical 42 d
  fig_violin_clinical.png              main: per-patient RE, measurement vs clinical
  supp_violin_scenarios.png, supp_violin_interval.png, supp_violin_passes_<t>.png
  fig_mape_vs_passes_clinical.png, fig_interval_clinical.png
  paper_analysis/clinical_numbers.json

Usage:  python safov_clinical_analysis.py
"""
from __future__ import annotations

import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import safov_paper_analysis as pa
from safov_paper_analysis import (TRACERS, SHORT, TEXNAME, UNI, REGIONS, LABEL, DELTA, C_TRACER,
                                  C_DYN, C_LATE, TEXT, TEXT2, OUT, TAB, FIG, SAFOV_ROOT,
                                  describe, rank, boot, fci, style)

CLIN_DT = 42
SCEN_ORDER = ("measurement", "fixed", "growth", "clinical")
SCEN_LABEL = {"measurement": "Measurement only (0 d)", "fixed": "Fixed growth",
              "growth": "Uncertain growth", "clinical": "Uncertain growth + biological change"}
C_SCEN = {"measurement": "#666666", "fixed": "#257de0", "growth": "#00b894", "clinical": "#f47230"}


def load_all() -> dict:
    S = {}
    for tname, t, *_ in TRACERS:
        E = pa.load("SAFOV", tname)
        for k, d in E.items():
            folder = SAFOV_ROOT / k[0] / tname / k[1]
            sc = {int(r["patient_idx"]): r["rel_error_by_scenario_%"]
                  for r in map(json.loads, (folder / "dosimetry_scenarios.jsonl").open())}
            est = {int(r["patient_idx"]): r["dosimetry"]["est_dose_gy"]
                   for r in map(json.loads, (folder / "dosimetry_patients.jsonl").open())}
            pats = d["patients"]
            d["sre"] = {"measurement": {0: {r: d["re0"][r] for r in REGIONS}},
                        "fixed": {dt: {r: d["re"][dt][r] for r in REGIONS} for dt in d["dts"]}}
            for scen in ("growth", "clinical"):
                d["sre"][scen] = {int(dt): {r: np.array([sc[p][scen][dt][r] for p in pats]) for r in REGIONS}
                                  for dt in sc[pats[0]][scen]}
            d["est"] = {r: np.array([est[p][r] for p in pats]) for r in REGIONS}
        S[t] = E
    return S


def clinical_view(E: dict, dt: int) -> dict:
    """E with err/mape replaced by the clinical-scenario errors at ΔT = dt (for rank())."""
    out = {}
    for k, d in E.items():
        e = {r: np.abs(d["sre"]["clinical"][dt][r]) for r in REGIONS}
        out[k] = {**d, "err": e, "mape": {r: float(e[r].mean()) for r in REGIONS}}
    return out


def re_of(d: dict, scen: str, dt: int = CLIN_DT) -> dict:
    return d["sre"][scen][0 if scen == "measurement" else dt]


def violin(ax, data, pos, color, width=0.7):
    data = [np.asarray(x) for x in data]
    v = ax.violinplot(data, positions=pos, widths=width, showextrema=False)
    for b in v["bodies"]:
        b.set_facecolor(color)
        b.set_edgecolor("white")
        b.set_linewidth(0.8)
        b.set_alpha(0.75)
    for x, y in zip(pos, data):
        q1, med, q3 = np.percentile(y, [25, 50, 75])
        ax.vlines(x, q1, q3, color=TEXT, lw=2.2)
        ax.plot(x, med, "o", ms=4.5, mfc="white", mec=TEXT, mew=1.0)


def clip_note(ax, data, lo, hi):
    n = sum(int(np.sum((np.asarray(x) < lo) | (np.asarray(x) > hi))) for x in data)
    tot = sum(len(x) for x in data)
    if n:
        ax.text(0.99, 0.98, f"{100 * n / tot:.1f}% outside", transform=ax.transAxes,
                ha="right", va="top", fontsize=7, color=TEXT2)


def _lafov_clinical_selection() -> dict[str, tuple[str, str]]:
    """LAFOV protocol selected in the clinical scenario (δ = 5), per tracer: (mode, folder).

    Read from TDT-LAFOV/Manuscript/clinical/selection.csv (lafov_clinical_analysis.py),
    i.e. the protocols reported in the LAFOV paper."""
    sel = pd.read_csv(pa.TDT / "Manuscript" / "clinical" / "selection.csv")
    out = {}
    for _, r in sel.iterrows():
        t = next(s for s in UNI if UNI[s] == r["tracer"])
        mode = "dyn+late" if r["overall_d5"] == r["late_d5"] else "dyn"
        out[t] = (mode, r["overall_d5"])
    return out


def safov_vs_lafov_clinical(S: dict, sel: dict, trs: list[str]) -> dict:
    """Selected SAFOV vs selected LAFOV protocol, clinical scenario at CLIN_DT.

    Paired on the same validation patients; Wilcoxon on |RE|, bootstrap CI of the
    mean difference (own generator, so the other tables are unchanged), Holm
    across tracers per region.  Writes main_selected_vs_lafov_clinical.tex and
    clinical_safov_vs_lafov.csv."""
    rng = np.random.default_rng(20240602)

    def bci(x):
        m = x[rng.integers(0, len(x), (pa.N_BOOT, len(x)))].mean(1)
        return float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))

    lsel = _lafov_clinical_selection()
    rows, labels = [], {}
    for t in trs:
        tname = next(x[0] for x in TRACERS if x[1] == t)
        ks = sel[(t, "overall")]
        ds = S[t][ks]
        mode, folder = lsel[t]
        L = pa.load("LAFOV", tname)
        dl = L[(mode, folder)]
        lsc = {int(r["patient_idx"]): r["rel_error_by_scenario_%"]
               for r in map(json.loads, (pa.LAFOV_ROOT / mode / tname / folder / "dosimetry_scenarios.jsonl").open())}
        assert list(dl["patients"]) == list(ds["patients"]), "SAFOV and LAFOV patients differ"
        labels[t] = (describe(ds), describe(dl), describe(ds, True), describe(dl, True))
        for r in REGIONS:
            a = np.abs(re_of(ds, "clinical")[r])
            b = np.abs(np.array([lsc[p]["clinical"][str(CLIN_DT)][r] if str(CLIN_DT) in lsc[p]["clinical"]
                                 else lsc[p]["clinical"][CLIN_DT][r] for p in ds["patients"]]))
            lo, hi = bci(a - b)
            rows.append({"tracer": t, "region": r, "safov": labels[t][0], "lafov": labels[t][1],
                         "mape_safov": a.mean(), "mape_lafov": b.mean(), "diff": (a - b).mean(),
                         "ci_lo": lo, "ci_hi": hi, "p": pa.wil(a, b)})
    D = pd.DataFrame(rows)
    D["p_holm"] = np.nan
    for r, g in D.groupby("region"):
        D.loc[g.index, "p_holm"] = pa.holm(g.p.values)
    D.to_csv(OUT / "clinical_safov_vs_lafov.csv", index=False)
    lines = []
    for t in trs:
        sub = D[D.tracer == t].set_index("region")
        lines.append(rf"\multirow{{3}}{{*}}{{{TEXNAME[t]}}} & SAFOV: {labels[t][2]} & "
                     + " & ".join(f"{sub.loc[r, 'mape_safov']:.1f}" for r in REGIONS) + r" \\")
        lines.append(rf" & LAFOV: {labels[t][3]} & "
                     + " & ".join(f"{sub.loc[r, 'mape_lafov']:.1f}" for r in REGIONS) + r" \\")
        lines.append(r" & \textit{Difference (SAFOV $-$ LAFOV)} & "
                     + " & ".join(pa.fdiff(sub.loc[r]) for r in REGIONS) + r" \\")
        lines.append(r"\midrule")
    (TAB / "main_selected_vs_lafov_clinical.tex").write_text("\n".join(lines[:-1]) + "\n")
    return {t: {"safov": labels[t][0], "lafov": labels[t][1],
                **{r: {k: round(float(D[(D.tracer == t) & (D.region == r)][k].iloc[0]), 2)
                       for k in ("mape_safov", "mape_lafov", "diff", "ci_lo", "ci_hi", "p_holm")}
                   for r in REGIONS}} for t in trs}


def main() -> None:
    S = load_all()
    trs = [t[1] for t in TRACERS]
    sel, sel_meas, sel_d = {}, {}, {}
    for t in trs:
        E, Ec = S[t], clinical_view(S[t], CLIN_DT)
        for scope, keys in (("overall", list(E)), ("dyn", [k for k in E if k[0] == "dyn"]),
                            ("dyn+late", [k for k in E if k[0] == "dyn+late"])):
            sel[(t, scope)] = rank(Ec, DELTA, keys)[0]          # selection on the clinical scenario
            sel_meas[(t, scope)] = rank(E, DELTA, keys)[0]      # measurement error (sensitivity)
        for dl in (0.0, 5.0, 10.0):
            sel_d[(t, dl)] = rank(Ec, dl)[0]
        # the selected protocol represents its own group (shown with the best of the other group)
        ko = sel[(t, "overall")]
        sel[(t, ko[0])] = ko
    num = {"clin_dt": CLIN_DT}

    # ── Tables ───────────────────────────────────────────────────────────────
    def mape_ci(e):
        a = np.abs(e)
        lo, hi = boot(a)
        return a.mean(), lo, hi

    # main: best dyn / best dyn+late under the clinical scenario
    lines = []
    for t in trs:
        ks = sel[(t, "overall")]
        for i, k in enumerate((sel[(t, "dyn")], sel[(t, "dyn+late")])):
            re = re_of(S[t][k], "clinical")
            mark = r"$^{\dagger}$" if k == ks else ""
            lead = rf"\multirow{{2}}{{*}}{{{TEXNAME[t]}}}" if i == 0 else ""
            lines.append(f"{lead} & {describe(S[t][k], True)}{mark} & "
                         + " & ".join(fci(*mape_ci(re[r])) for r in REGIONS) + r" \\")
        lines.append(r"\midrule")
    (TAB / "main_selected_clinical.tex").write_text("\n".join(lines[:-1]) + "\n")

    # supp: all protocols, clinical 42 d
    for t in trs:
        E, ks = S[t], sel[(t, "overall")]
        lines = []
        for mode, title in (("dyn", "Dynamic only"), ("dyn+late", "Dynamic + delayed pass")):
            lines.append(rf"\multicolumn{{6}}{{@{{}}l}}{{\textit{{{title}}}}} \\")
            keys = sorted([k for k in E if k[0] == mode],
                          key=lambda k: (E[k]["dur"], E[k]["late_h"] or 0, k[1]))
            for k in keys:
                d = E[k]
                re = re_of(d, "clinical")
                star = r"$^{\dagger}$" if k == ks else ""
                late = "--" if mode == "dyn" else f"{d['late_h']:.1f} ({d['criteria'].replace(',', '/')})"
                lines.append(f"{d['n_passes']} ({d['dur']}){star} & {late} & "
                             + " & ".join(fci(*mape_ci(re[r])) for r in REGIONS) + r" \\")
            lines.append(r"\midrule")
        (TAB / f"supp_mape_clinical_{t}.tex").write_text("\n".join(lines[:-1]) + "\n")

    # supp: four scenarios for the selected protocol
    rows, lines = [], []
    for t in trs:
        d = S[t][sel[(t, "overall")]]
        for i, scen in enumerate(SCEN_ORDER):
            re = re_of(d, scen)
            cells = []
            for r in REGIONS:
                m, lo, hi = mape_ci(re[r])
                med, q1, q3 = np.percentile(re[r], [50, 25, 75])
                rows.append({"tracer": t, "scenario": scen, "region": r, "mape": m, "lo": lo, "hi": hi,
                             "median_re": med, "q1": q1, "q3": q3})
                cells.append(f"{m:.1f} ({med:+.1f})")
            lead = rf"\multirow{{4}}{{*}}{{{TEXNAME[t]}}}" if i == 0 else ""
            lab = {"measurement": "Measurement only, 0 d", "fixed": f"Fixed growth, {CLIN_DT} d",
                   "growth": f"Uncertain growth, {CLIN_DT} d",
                   "clinical": f"+ biological change, {CLIN_DT} d"}[scen]
            lines.append(f"{lead} & {lab} & " + " & ".join(cells) + r" \\")
        lines.append(r"\midrule")
    (TAB / "supp_scenarios.tex").write_text("\n".join(lines[:-1]) + "\n")
    SC = pd.DataFrame(rows)
    SC.to_csv(OUT / "clinical_scenarios.csv", index=False)

    # supp: interval, clinical scenario
    rows, lines = [], []
    for t in trs:
        d = S[t][sel[(t, "overall")]]
        dts = sorted(d["sre"]["clinical"])
        for i, dt in enumerate(dts):
            cells = []
            for r in REGIONS:
                e = d["sre"]["clinical"][dt][r]
                m, lo, hi = mape_ci(e)
                rows.append({"tracer": t, "delta_t": dt, "region": r, "mape": m, "lo": lo, "hi": hi,
                             "median_re": float(np.median(e)), "bias": float(e.mean()),
                             "mape_fixed": float(np.abs(d["sre"]["fixed"][dt][r]).mean())})
                cells.append(f"{m:.1f} ({np.median(e):+.1f})")
            lead = rf"\multirow{{{len(dts)}}}{{*}}{{{TEXNAME[t]}}}" if i == 0 else ""
            lines.append(f"{lead} & {dt} & " + " & ".join(cells) + r" \\")
        lines.append(r"\midrule")
    (TAB / "supp_interval_clinical.tex").write_text("\n".join(lines[:-1]) + "\n")
    IV = pd.DataFrame(rows)
    IV.to_csv(OUT / "clinical_interval.csv", index=False)

    # supp: selected-protocol summary, clinical 42 d (true dose from est / (1 + RE))
    lines = []
    for t in trs:
        d = S[t][sel[(t, "overall")]]
        re = re_of(d, "clinical")
        for i, r in enumerate(REGIONS):
            gt = d["est"][r] / (1 + re[r] / 100)
            ag = np.abs(d["est"][r] - gt)
            med, q1, q3 = np.percentile(re[r], [50, 25, 75])
            lead = rf"\multirow{{4}}{{*}}{{{TEXNAME[t]}}}" if i == 0 else ""
            lines.append(f"{lead} & {LABEL[r]} & {np.median(gt):.2f} & {np.abs(re[r]).mean():.1f} & "
                         f"{med:+.1f} ({q1:+.1f}, {q3:+.1f}) & "
                         f"{np.median(ag):.3f} ({np.percentile(ag, 25):.3f}, {np.percentile(ag, 75):.3f})"
                         + r" \\")
        lines.append(r"\midrule")
    (TAB / "supp_selected_summary_clinical.tex").write_text("\n".join(lines[:-1]) + "\n")

    for t in trs:
        d = S[t][sel[(t, "overall")]]
        num[t] = {"selected": describe(d)}
        for scen in SCEN_ORDER:
            re = re_of(d, scen)
            num[t][scen] = {r: {"mape": round(float(np.abs(re[r]).mean()), 1),
                                "median_re": round(float(np.median(re[r])), 1),
                                "q1": round(float(np.percentile(re[r], 25)), 1),
                                "q3": round(float(np.percentile(re[r], 75)), 1)} for r in REGIONS}
        num[t]["dyn_by_passes_clinical"] = {
            r: [round(float(np.abs(re_of(S[t][next(k for k in S[t] if k[0] == "dyn" and S[t][k]["n_passes"] == n)],
                                         "clinical")[r]).mean()), 1) for n in range(1, 11)] for r in REGIONS}
    (OUT / "clinical_numbers.json").write_text(json.dumps(num, indent=1, ensure_ascii=False))

    # supp: best dyn vs best dyn+late, clinical 42 d, paired Wilcoxon, Holm across tracers
    rows = []
    for t in trs:
        E = S[t]
        kd, kl = sel[(t, "dyn")], sel[(t, "dyn+late")]
        for r in REGIONS:
            a, b = np.abs(re_of(E[kl], "clinical")[r]), np.abs(re_of(E[kd], "clinical")[r])
            lo, hi = boot(a - b)
            rows.append({"tracer": t, "region": r, "dyn": describe(E[kd]), "late": describe(E[kl]),
                         "mape_dyn": b.mean(), "mape_late": a.mean(), "diff": (a - b).mean(),
                         "ci_lo": lo, "ci_hi": hi, "p": pa.wil(a, b)})
    DL = pd.DataFrame(rows)
    DL["p_holm"] = np.nan
    for r, g in DL.groupby("region"):
        DL.loc[g.index, "p_holm"] = pa.holm(g.p.values)
    DL.to_csv(OUT / "clinical_delayed_vs_dynamic.csv", index=False)
    lines = []
    for t in trs:
        sub = DL[DL.tracer == t].set_index("region")
        kd, kl = sel[(t, "dyn")], sel[(t, "dyn+late")]
        lines.append(rf"\multirow{{3}}{{*}}{{{TEXNAME[t]}}} & {describe(S[t][kd], True)} & "
                     + " & ".join(f"{sub.loc[r, 'mape_dyn']:.1f}" for r in REGIONS) + r" \\")
        lines.append(rf" & {describe(S[t][kl], True)} & "
                     + " & ".join(f"{sub.loc[r, 'mape_late']:.1f}" for r in REGIONS) + r" \\")
        lines.append(r" & \textit{Difference (delayed $-$ dynamic only)} & "
                     + " & ".join(pa.fdiff(sub.loc[r]) for r in REGIONS) + r" \\")
        lines.append(r"\midrule")
    (TAB / "supp_delayed_vs_dynamic_clinical.tex").write_text("\n".join(lines[:-1]) + "\n")

    # supp: selection sensitivity (clinical δ = 0, 5, 10; measurement δ = 5)
    lines = []
    for t in trs:
        cells = [describe(S[t][sel_d[(t, d_)]], True) for d_ in (0.0, 5.0, 10.0)]
        cells.append(describe(S[t][sel_meas[(t, "overall")]], True))
        lines.append(f"{TEXNAME[t]} & " + " & ".join(cells) + r" \\")
    (TAB / "supp_selection_clinical.tex").write_text("\n".join(lines) + "\n")

    # clinical interval: each ΔT vs 0 d (paired Wilcoxon on |RE|, Holm across tracers)
    IV["p_holm"] = np.nan
    for t in trs:
        d = S[t][sel[(t, "overall")]]
        for r in REGIONS:
            for dt in sorted(d["sre"]["clinical"]):
                if dt:
                    m = (IV.tracer == t) & (IV.region == r) & (IV.delta_t == dt)
                    IV.loc[m, "p"] = pa.wil(np.abs(d["sre"]["clinical"][dt][r]), np.abs(d["sre"]["clinical"][0][r]))
    for (r, dt), g in IV[IV.delta_t > 0].groupby(["region", "delta_t"]):
        IV.loc[g.index, "p_holm"] = pa.holm(g.p.values)
    IV.to_csv(OUT / "clinical_interval.csv", index=False)

    num["selected_measurement"] = {t: describe(S[t][sel_meas[(t, "overall")]]) for t in trs}
    num["selected_dyn"] = {t: describe(S[t][sel[(t, "dyn")]]) for t in trs}
    num["selected_late"] = {t: describe(S[t][sel[(t, "dyn+late")]]) for t in trs}
    if (pa.TDT / "Manuscript" / "clinical" / "selection.csv").exists():
        num["vs_lafov_clinical"] = safov_vs_lafov_clinical(S, sel, trs)
    else:
        print("note: TDT-LAFOV/Manuscript/clinical/selection.csv not found (run "
              "lafov_clinical_analysis.py in TDT-LAFOV) — skipped the clinical SAFOV-vs-LAFOV table")
    (OUT / "clinical_numbers.json").write_text(json.dumps(num, indent=1, ensure_ascii=False))

    # ── Figures ──────────────────────────────────────────────────────────────
    YL = (-60, 60)
    # Main: selected protocols, measurement only vs clinical (paired violins)
    fig, axs = plt.subplots(1, 4, figsize=(13, 3.9), layout="constrained", sharey=True)
    for j, r in enumerate(REGIONS):
        ax = axs[j]
        allv = []
        for i, t in enumerate(trs):
            d = S[t][sel[(t, "overall")]]
            a, b = d["sre"]["clinical"][0][r], re_of(d, "clinical")[r]
            violin(ax, [a], [i - 0.2], C_SCEN["measurement"], 0.38)
            violin(ax, [b], [i + 0.2], C_SCEN["clinical"], 0.38)
            allv += [a, b]
        ax.axhline(0, color="#999999", lw=1, zorder=0)
        ax.set_xticks(range(len(trs)), [UNI[t] for t in trs])
        ax.set_ylim(*YL)
        clip_note(ax, allv, *YL)
        ax.set_title(LABEL[r], fontsize=11, color=TEXT)
        style(ax)
    axs[0].set_ylabel("Relative dose error (%)", color=TEXT2, fontsize=9)
    fig.legend([matplotlib.patches.Patch(color=C_SCEN["measurement"], alpha=0.75),
                matplotlib.patches.Patch(color=C_SCEN["clinical"], alpha=0.75)],
               ["Therapy on the PET day (biological change)",
                f"Therapy {CLIN_DT} days after PET (tumor growth + biological change)"],
               loc="outside upper center", ncol=2, frameon=False, fontsize=9)
    fig.savefig(FIG / "fig_violin_clinical.png", dpi=200)
    plt.close(fig)

    # Supp: four scenarios, selected protocol, tracers × regions
    fig, axs = plt.subplots(len(trs), 4, figsize=(13, 13), layout="constrained", sharey=True, sharex=True)
    for i, t in enumerate(trs):
        d = S[t][sel[(t, "overall")]]
        for j, r in enumerate(REGIONS):
            ax = axs[i, j]
            data = []
            for s_, scen in enumerate(SCEN_ORDER):
                x = re_of(d, scen)[r]
                violin(ax, [x], [s_], C_SCEN[scen], 0.75)
                data.append(x)
            ax.axhline(0, color="#999999", lw=1, zorder=0)
            ax.set_ylim(*YL)
            clip_note(ax, data, *YL)
            ax.set_xticks(range(4), ["0 d", "Fixed", "Uncert.", "Clin."])
            style(ax)
            if i == 0:
                ax.set_title(LABEL[r], fontsize=11, color=TEXT)
            if j == 0:
                ax.set_ylabel(f"{UNI[t]}\nRelative dose error (%)", color=TEXT2, fontsize=9)
    fig.legend([matplotlib.patches.Patch(color=C_SCEN[s], alpha=0.75) for s in SCEN_ORDER],
               ["Measurement only (0 d)", f"Fixed growth ({CLIN_DT} d)", f"Uncertain growth ({CLIN_DT} d)",
                f"Uncertain growth + biological change ({CLIN_DT} d)"],
               loc="outside upper center", ncol=4, frameon=False, fontsize=9)
    fig.savefig(FIG / "supp_violin_scenarios.png", dpi=170)
    plt.close(fig)

    # Supp: clinical scenario vs interval, selected protocol
    fig, axs = plt.subplots(len(trs), 4, figsize=(13, 13), layout="constrained", sharey=True, sharex=True)
    for i, t in enumerate(trs):
        d = S[t][sel[(t, "overall")]]
        dts = sorted(d["sre"]["clinical"])
        for j, r in enumerate(REGIONS):
            ax = axs[i, j]
            data = [d["sre"]["clinical"][dt][r] for dt in dts]
            violin(ax, data, list(range(len(dts))), C_TRACER[t], 0.75)
            ax.axhline(0, color="#999999", lw=1, zorder=0)
            ax.set_ylim(*YL)
            clip_note(ax, data, *YL)
            ax.set_xticks(range(len(dts)), [str(x) for x in dts])
            style(ax)
            if i == 0:
                ax.set_title(LABEL[r], fontsize=11, color=TEXT)
            if j == 0:
                ax.set_ylabel(f"{UNI[t]}\nRelative dose error (%)", color=TEXT2, fontsize=9)
            if i == len(trs) - 1:
                ax.set_xlabel("PET-to-therapy interval (days)", color=TEXT2, fontsize=9)
    fig.savefig(FIG / "supp_violin_interval.png", dpi=170)
    plt.close(fig)

    # Supp: all protocols per tracer (clinical 42 d)
    for t in trs:
        E, ks = S[t], sel[(t, "overall")]
        crit = E[ks]["criteria"].split(",")[0] if ks[0] == "dyn+late" else "L"
        dyn = {E[k]["n_passes"]: k for k in E if k[0] == "dyn"}
        late = {E[k]["n_passes"]: k for k in E if k[0] == "dyn+late" and crit in E[k]["criteria"].split(",")}
        fig, axs = plt.subplots(4, 1, figsize=(11, 11), layout="constrained", sharex=True)
        for j, r in enumerate(REGIONS):
            ax = axs[j]
            data = []
            for keys, col, off in ((dyn, C_DYN, -0.2), (late, C_LATE, 0.2)):
                n = sorted(keys)
                x = [re_of(E[keys[m]], "clinical")[r] for m in n]
                violin(ax, x, [m + off for m in n], col, 0.38)
                data += x
            ax.axhline(0, color="#999999", lw=1, zorder=0)
            ax.set_ylim(*YL)
            clip_note(ax, data, *YL)
            ax.set_ylabel(f"{LABEL[r]}\nRelative dose error (%)", color=TEXT2, fontsize=9)
            style(ax)
        axs[-1].set_xticks(range(1, 11))
        axs[-1].set_xlabel("Dynamic passes (6 min each)", color=TEXT2, fontsize=9)
        fig.legend([matplotlib.patches.Patch(color=C_DYN, alpha=0.75), matplotlib.patches.Patch(color=C_LATE, alpha=0.75)],
                   ["Dynamic only", f"Dynamic + delayed pass ({crit}-optimal)"],
                   loc="outside upper center", ncol=2, frameon=False, fontsize=9,
                   title=f"{UNI[t]}: clinical scenario, {CLIN_DT} days", title_fontsize=10)
        fig.savefig(FIG / f"supp_violin_passes_{t}.png", dpi=170)
        plt.close(fig)

    # Clinical MAPE vs passes (same layout as fig_mape_vs_passes)
    fig, axs = plt.subplots(5, 4, figsize=(13, 13.5), layout="constrained", sharex=True)
    for i, t in enumerate(trs):
        E, ks = S[t], sel[(t, "overall")]
        crit = E[ks]["criteria"].split(",")[0] if ks[0] == "dyn+late" else "L"
        dyn = {E[k]["n_passes"]: k for k in E if k[0] == "dyn"}
        late = {E[k]["n_passes"]: k for k in E if k[0] == "dyn+late" and crit in E[k]["criteria"].split(",")}
        for j, r in enumerate(REGIONS):
            ax = axs[i, j]
            for keys, col, lab, off in ((dyn, C_DYN, "Dynamic only", -0.12),
                                        (late, C_LATE, "Dynamic + delayed pass", 0.12)):
                n = sorted(keys)
                e = [np.abs(re_of(E[keys[m]], "clinical")[r]) for m in n]
                mm = np.array([x.mean() for x in e])
                ci = np.array([boot(x) for x in e])
                ax.errorbar(np.array(n) + off, mm, yerr=[mm - ci[:, 0], ci[:, 1] - mm], fmt="-o", ms=4,
                            lw=1.8, color=col, elinewidth=0.9, capsize=0, label=lab)
            off = 0.12 if ks[0] == "dyn+late" else -0.12
            ax.plot(E[ks]["n_passes"] + off, np.abs(re_of(E[ks], "clinical")[r]).mean(), "o", ms=12,
                    mfc="none", mec=TEXT, mew=1.2, label="Selected protocol")
            ax.set_ylim(bottom=0)
            style(ax)
            if i == 0:
                ax.set_title(LABEL[r], fontsize=11, color=TEXT)
            if j == 0:
                ax.set_ylabel(f"{UNI[t]}\nDose MAPE (%)", color=TEXT2, fontsize=9)
                ax.text(0.97, 0.05, f"delayed pass: {crit}-optimal", transform=ax.transAxes, ha="right",
                        va="bottom", fontsize=8, color=C_LATE)
            if i == len(trs) - 1:
                ax.set_xlabel("Dynamic passes (6 min each)", color=TEXT2, fontsize=9)
                ax.set_xticks(range(1, 11))
    h, l = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="outside upper center", ncol=3, frameon=False, fontsize=9,
               title=f"Clinical scenario: {CLIN_DT} days, uncertain tumor growth + biological change",
               title_fontsize=9)
    fig.savefig(FIG / "fig_mape_vs_passes_clinical.png", dpi=200)
    plt.close(fig)

    # Interval: clinical (solid, CI band) and fixed growth (dashed)
    fig, axs = plt.subplots(1, 4, figsize=(13, 3.6), layout="constrained", sharex=True)
    for j, r in enumerate(REGIONS):
        ax = axs[j]
        for t in trs:
            sub = IV[(IV.tracer == t) & (IV.region == r)].sort_values("delta_t")
            ax.plot(sub.delta_t, sub.mape, "-o", ms=4.5, lw=1.8, color=C_TRACER[t], label=UNI[t])
            ax.fill_between(sub.delta_t, sub.lo, sub.hi, color=C_TRACER[t], alpha=0.12, lw=0)
        ax.axvline(CLIN_DT, color="#999999", lw=0.8, ls=":")
        ax.set_xticks(sorted(IV.delta_t.unique()))
        ax.set_xlabel("PET-to-therapy interval (days)", color=TEXT2, fontsize=9)
        ax.set_title(LABEL[r], fontsize=11, color=TEXT)
        ax.set_ylim(bottom=0)
        style(ax)
    axs[0].set_ylabel("Dose MAPE (%)", color=TEXT2, fontsize=9)
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, loc="outside upper center", ncol=5, frameon=False, fontsize=9,
               title="Selected SAFOV protocol", title_fontsize=9)
    fig.savefig(FIG / "fig_interval_clinical.png", dpi=200)
    plt.close(fig)

    print(json.dumps({t: {s: {r: num[t][s][r]["mape"] for r in REGIONS} for s in SCEN_ORDER}
                      for t in trs}, indent=1))


if __name__ == "__main__":
    main()
