"""All numbers, tables and figures of the SAFOV manuscript and supplement.

Inputs
  SAFOV : cgn_results_SAFOV[_26cm]/<dyn|dyn+late>/<tracer>/<protocol>/dosimetry_patients.jsonl
  LAFOV : ../TDT-LAFOV/cgn_results_LAFOV/...  (same 300 validation patients, same true doses)
  results_SAFOV/<tracer>/{best_selections.jsonl, stage_b_scores.csv, run_settings.json}

Outputs
  paper_analysis/*.csv               every table in machine-readable form
  TDT-SAFOV-PAPER/tables/*.tex           LaTeX table bodies (\\input in main.tex / supp.tex)
  TDT-SAFOV-PAPER/figures/*.png          figures
  paper_analysis/numbers.json        numbers quoted in the text

Statistics follow the LAFOV study (TDT/plot_cgn_results.py, paired_protocol_stats.py):
  selection   Kidney → SG → RTB → primary tumour; at each region the lowest-MAPE protocol
              is compared with every other remaining one (paired two-sided Wilcoxon on
              |RE|, Holm); a protocol is dropped if significantly worse AND ≥ δ points
              higher (δ = 5; sensitivity 0, 10).  Ties → no delayed scan, then shortest
              dynamic scan, then lowest kidney MAPE.
  contrasts   paired Wilcoxon on |RE|, 95 % bootstrap CI of the mean difference
              (2,000 resamples), Holm across the five tracers within region × contrast.

Usage:  python safov_paper_analysis.py
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

HERE = Path(__file__).resolve().parent
import safov_config as _scfg  # noqa: E402  (puts TDT-LAFOV on sys.path)
TDT = _scfg.TDT_DIR

import tdt_config as _tdt  # noqa: E402  (RESULTS_SUFFIX: "" or "_noprior" ablation)
_SFX = _tdt.RESULTS_SUFFIX
SAFOV_ROOT = _scfg.CGN_ROOT                 # cgn_results_SAFOV[_26cm][_noprior]
LAFOV_ROOT = TDT / f"cgn_results_LAFOV{_SFX}"
RES_ROOT = _scfg.RESULTS_ROOT              # protocol optimization (shared by the ablation)
OUT = _scfg.ANALYSIS_ROOT                  # paper_analysis[_26cm][_noprior]
PAPER = _scfg.PAPER_DIR                    # TDT-SAFOV-PAPER (22.5 cm) / TDT-SAFOV-26cm-PAPER
# the no-prior ablation must not overwrite the manuscript tables / figures
FIG = PAPER / "figures" if not _SFX else OUT / "figures"
TAB = PAPER / "tables" if not _SFX else OUT / "tables"
for d in (OUT, FIG, TAB):
    d.mkdir(parents=True, exist_ok=True)

TRACERS = [  # (folder name, short, LaTeX, half-life h)
    ("¹⁸F-PSMA-1007 and ¹⁷⁷Lu-PSMA-617", "18F", r"\iso{18}{F}", 1.829),
    ("⁶⁸Ga-PSMA-617 and ¹⁷⁷Lu-PSMA-617", "68Ga", r"\iso{68}{Ga}", 1.128),
    ("⁴⁴Sc-PSMA-617 and ¹⁷⁷Lu-PSMA-617", "44Sc", r"\iso{44}{Sc}", 4.042),
    ("⁶⁴Cu-PSMA-617 and ¹⁷⁷Lu-PSMA-617", "64Cu", r"\iso{64}{Cu}", 12.70),
    ("⁸⁹Zr-PSMA-617 and ¹⁷⁷Lu-PSMA-617", "89Zr", r"\iso{89}{Zr}", 78.41),
]
SHORT = {t[0]: t[1] for t in TRACERS}
TEXNAME = {t[1]: t[2] for t in TRACERS}
UNI = {"18F": "¹⁸F", "68Ga": "⁶⁸Ga", "44Sc": "⁴⁴Sc", "64Cu": "⁶⁴Cu", "89Zr": "⁸⁹Zr"}
REGIONS = ["Kidney", "SG", "TumorRest", "Tumor1"]
EXTRA = ["RedMarrow", "Blood", "Rest"]
LABEL = {"Kidney": "Kidneys", "SG": "Salivary glands", "TumorRest": "RTB", "Tumor1": "Primary tumor",
         "RedMarrow": "Red marrow", "Blood": "Blood", "Rest": "Remainder of body"}
DELTA, DELTAS = 5.0, (0.0, 5.0, 10.0)
N_BOOT = 2000
RNG = np.random.default_rng(20240601)
# Validated categorical palette (dataviz reference palette, light mode), fixed order
C_DYN, C_LATE, C_LAFOV = "#257de0", "#f47230", "#666666"
C_TRACER = {"18F": "#257de0", "68Ga": "#f47230", "44Sc": "#00b894", "64Cu": "#f2a600", "89Zr": "#ee7fac"}
TEXT, TEXT2, GRID = "#191919", "#666666", "#e6e6e6"


# ── Loading ──────────────────────────────────────────────────────────────────
def _lafov_meta(tracer: str) -> dict:
    """LAFOV folder → (window start min, late start h), via TDT's own deduplication."""
    import inverse_problem_sweep as ips
    sel, _ = ips.load_protocol_inputs(tracer)
    meta = {}
    for mode, late in (("dyn", False), ("dyn+late", True)):
        for folder, info in ips.deduplicate_protocols(sel, late).items():
            s = info["selection"]
            meta[(mode, folder)] = {"start_min": s["dyn_protocol"][0][0] / 60.0,
                                    "late_h": s["late_start_h"] if late else None}
    return meta


# SAFOV protocol arms included in this analysis (safov_geometry.base_protocols);
# default arm A (N passes from injection), as in the paper so far.
ANALYSIS_ARMS: list[str] = [a.strip() for a in os.environ.get("SAFOV_ANALYSIS_ARMS", "A").split(",")]


def load(geom: str, tracer: str) -> dict:
    root = SAFOV_ROOT if geom == "SAFOV" else LAFOV_ROOT
    lmeta = _lafov_meta(tracer) if geom == "LAFOV" else {}
    out = {}
    for mode in ("dyn", "dyn+late"):
        for f in sorted((root / mode / tracer).glob("*/dosimetry_patients.jsonl")):
            recs = sorted(map(json.loads, f.open()), key=lambda r: r["patient_idx"])
            r0 = recs[0]
            prot = f.parent.name
            d = {"mode": mode, "protocol": prot, "geom": geom,
                 "criteria": ",".join(r0.get("criteria", [])),
                 "patients": np.array([r["patient_idx"] for r in recs])}
            if geom == "SAFOV":
                arm = r0.get("arm", "A")
                if arm not in ANALYSIS_ARMS:
                    continue
                d |= {"arm": arm, "n_passes": int(r0["n_passes"]), "dur": 6 * int(r0["n_passes"]),
                      "start_min": float(r0.get("dyn_start_min", 0.0)), "soc": bool(r0.get("soc", False)),
                      "late_h": r0.get("late_start_h")}
            else:
                m = lmeta[(mode, prot)]
                d |= {"n_passes": None, "dur": int(r0["dyn_total_min"]),
                      "start_min": m["start_min"], "late_h": m["late_h"]}
            dts = sorted(int(k) for k in r0["dosimetry"]["rel_error_by_delta_t_%"])
            d["dts"] = dts
            d["re"] = {dt: {k: np.array([r["dosimetry"]["rel_error_by_delta_t_%"][str(dt)][k]
                                         for r in recs]) for k in REGIONS + ["Blood"]} for dt in dts}
            d["re0"] = {k: np.array([r["dosimetry"]["rel_error_%"][k] for r in recs])
                        for k in REGIONS + EXTRA}
            d["abs_gy"] = {k: np.array([r["dosimetry"]["abs_error"][k] for r in recs])
                           for k in REGIONS + EXTRA}
            d["gt_gy"] = {k: np.array([r["dosimetry"]["gt_dose_gy"][k] for r in recs])
                          for k in REGIONS + EXTRA}
            d["err"] = {k: np.abs(d["re0"][k]) for k in REGIONS + EXTRA}
            d["mape"] = {k: float(d["err"][k].mean()) for k in REGIONS + EXTRA}
            out[(mode, prot)] = d
    pats = {tuple(v["patients"]) for v in out.values()}
    assert len(pats) == 1, f"{geom} {tracer}: protocols do not share patients"
    return out


def describe(d: dict, tex: bool = False) -> str:
    """Human-readable protocol label."""
    late = ""
    if d["mode"] == "dyn+late":
        late = f" + delayed {d['late_h']:.1f} h" if not tex else f" + delayed {d['late_h']:.1f}~h"
    if d["geom"] == "SAFOV":
        n = d["n_passes"]
        dyn = f"{n} pass{'es' if n > 1 else ''} ({d['dur']} min)"
    else:
        s = d["start_min"]
        dyn = f"{d['dur']}-min dynamic" if s == 0 else f"15-min window {s:.0f}–{s + 15:.0f} min"
        if tex:
            dyn = dyn.replace("–", "--")
    crit = f" [{d['criteria'].replace(',', '/')}]" if d["mode"] == "dyn+late" and d["geom"] == "SAFOV" else ""
    return dyn + late + crit


# ── Statistics ───────────────────────────────────────────────────────────────
def holm(p) -> np.ndarray:
    p = np.asarray(p, float)
    adj = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    q = p[ok]
    order = np.argsort(q)
    out = np.empty_like(q)
    run = 0.0
    for r, i in enumerate(order):
        run = max(run, (len(q) - r) * q[i])
        out[i] = min(1.0, run)
    adj[ok] = out
    return adj


def wil(a, b) -> float:
    d = np.asarray(a) - np.asarray(b)
    return float(wilcoxon(a, b).pvalue) if np.any(d != 0) else 1.0


def boot(x) -> tuple[float, float]:
    x = np.asarray(x)
    m = x[RNG.integers(0, len(x), (N_BOOT, len(x)))].mean(1)
    return float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))


def rank(E: dict, delta: float = DELTA, keys=None):
    """TDT selection rule. Returns (selected key, tied keys in burden order, log)."""
    keep = list(E) if keys is None else list(keys)
    log = []
    for reg in REGIONS:
        if len(keep) <= 1:
            break
        best = min(keep, key=lambda k: E[k]["mape"][reg])
        others = [k for k in keep if k != best]
        p = holm([wil(E[k]["err"][reg], E[best]["err"][reg]) for k in others])
        drop = [k for k, q in zip(others, p)
                if q < 0.05 and E[k]["mape"][reg] - E[best]["mape"][reg] >= delta]
        keep = [k for k in keep if k not in drop]
        log.append((reg, best, drop))
    keep.sort(key=lambda k: (E[k]["mode"] == "dyn+late", E[k]["dur"], E[k]["mape"]["Kidney"], k[1]))
    return keep[0], keep, log


def contrast(Ea, ka, Eb, kb, reg: str, dt: int | None = None) -> dict:
    """|e_a| − |e_b| (negative favours a)."""
    if dt is None:
        a, b = Ea[ka]["err"][reg], Eb[kb]["err"][reg]
    else:
        a, b = np.abs(Ea[ka]["re"][dt][reg]), np.abs(Eb[kb]["re"][dt][reg])
    d = a - b
    lo, hi = boot(d)
    return {"mape_a": a.mean(), "mape_b": b.mean(), "diff": d.mean(), "ci_lo": lo, "ci_hi": hi,
            "p": wil(a, b)}


# ── Formatting ───────────────────────────────────────────────────────────────
def fp(p: float) -> str:
    if not np.isfinite(p):
        return "--"
    return "$<$0.001" if p < 0.001 else f"{p:.3f}"


def fci(m, lo, hi, nd=1) -> str:
    return f"{m:.{nd}f} [{lo:.{nd}f}, {hi:.{nd}f}]"


def fdiff(r) -> str:
    sig = r"$^{\ast}$" if r["p_holm"] < 0.05 else ""
    return f"{r['diff']:+.1f} [{r['ci_lo']:+.1f}, {r['ci_hi']:+.1f}]{sig}"


def style(ax):
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#999999")
    ax.tick_params(colors=TEXT2, labelsize=8)


# ── Main ─────────────────────────────────────────────────────────────────────
def main() -> None:
    S = {SHORT[t]: load("SAFOV", t) for t, *_ in TRACERS}
    L = {SHORT[t]: load("LAFOV", t) for t, *_ in TRACERS}
    trs = [t[1] for t in TRACERS]
    for t in trs:                                       # same patients in both geometries
        ps, pl = next(iter(S[t].values()))["patients"], next(iter(L[t].values()))["patients"]
        assert np.array_equal(ps, pl), t
    N = len(next(iter(S["68Ga"].values()))["patients"])
    num: dict = {"n_patients": N}

    # ── 1. Selection (SAFOV and LAFOV; overall, dyn only, dyn+late; δ = 0, 5, 10) ──
    sel = {}
    rows = []
    for geom, G in (("SAFOV", S), ("LAFOV", L)):
        for t in trs:
            E = G[t]
            for scope, keys in (("overall", list(E)),
                                ("dyn", [k for k in E if k[0] == "dyn"]),
                                ("dyn+late", [k for k in E if k[0] == "dyn+late"])):
                for dl in DELTAS:
                    k, tied, log = rank(E, dl, keys)
                    sel[(geom, t, scope, dl)] = k
                    rows.append({"geometry": geom, "tracer": t, "scope": scope, "delta": dl,
                                 "selected": describe(E[k]), "folder": f"{k[0]}/{k[1]}",
                                 "n_tied": len(tied),
                                 **{f"{r}_mape": E[k]["mape"][r] for r in REGIONS},
                                 "log": " | ".join(f"{LABEL[r]}: best {b[1]}, dropped {len(d)}"
                                                   for r, b, d in log)})
    SEL = pd.DataFrame(rows)
    SEL.to_csv(OUT / "selection.csv", index=False)
    print(SEL[(SEL.scope == "overall") & (SEL.delta == DELTA)][["geometry", "tracer", "selected"] +
                                                              [f"{r}_mape" for r in REGIONS]].round(1).to_string())

    # ── 2. Full per-protocol tables (SAFOV), MAPE [CI], bias ─────────────────
    full = []
    for t in trs:
        E = S[t]
        for k in sorted(E, key=lambda k: (k[0] == "dyn+late", E[k]["dur"], E[k]["late_h"] or 0, k[1])):
            d = E[k]
            row = {"tracer": t, "mode": k[0], "protocol": k[1], "label": describe(d),
                   "n_passes": d["n_passes"], "late_h": d["late_h"], "criteria": d["criteria"]}
            for r in REGIONS + EXTRA:
                lo, hi = boot(d["err"][r])
                row |= {f"{r}_mape": d["mape"][r], f"{r}_lo": lo, f"{r}_hi": hi,
                        f"{r}_bias": d["re0"][r].mean()}
            full.append(row)
    FULL = pd.DataFrame(full)
    FULL.to_csv(OUT / "safov_all_protocols.csv", index=False)

    for t in trs:                                       # supplementary table per tracer
        sub = FULL[FULL.tracer == t]
        selk = sel[("SAFOV", t, "overall", DELTA)]
        lines = []
        for mode, title in (("dyn", "Dynamic only"), ("dyn+late", "Dynamic + delayed pass")):
            lines.append(rf"\multicolumn{{6}}{{@{{}}l}}{{\textit{{{title}}}}} \\")
            for _, r in sub[sub["mode"] == mode].iterrows():
                star = r"$^{\dagger}$" if (r["mode"], r["protocol"]) == selk else ""
                late = "--" if mode == "dyn" else f"{r.late_h:.1f} ({r.criteria.replace(',', '/')})"
                cells = [fci(r[f"{g}_mape"], r[f"{g}_lo"], r[f"{g}_hi"]) for g in REGIONS]
                lines.append(f"{int(r.n_passes)} ({6 * int(r.n_passes)}){star} & {late} & "
                             + " & ".join(cells) + r" \\")
            lines.append(r"\midrule")
        (TAB / f"supp_mape_{t}.tex").write_text("\n".join(lines[:-1]) + "\n")

    # ── 3. Main table: selected SAFOV vs selected LAFOV, paired ──────────────
    comps = []
    for t in trs:
        ks, kl = sel[("SAFOV", t, "overall", DELTA)], sel[("LAFOV", t, "overall", DELTA)]
        # equal-duration LAFOV comparators: best 30-min and 60-min dynamic-only from injection
        l30 = rank(L[t], DELTA, [k for k in L[t] if k[0] == "dyn" and L[t][k]["dur"] == 30])[0]
        l60 = rank(L[t], DELTA, [k for k in L[t] if k[0] == "dyn" and L[t][k]["dur"] == 60])[0]
        s30 = next(k for k in S[t] if k[0] == "dyn" and S[t][k]["n_passes"] == 5)
        s60 = next(k for k in S[t] if k[0] == "dyn" and S[t][k]["n_passes"] == 10)
        for name, (ka, kb) in (("selected", (ks, kl)), ("dyn30", (s30, l30)), ("dyn60", (s60, l60))):
            for r in REGIONS:
                c = contrast(S[t], ka, L[t], kb, r)
                comps.append({"contrast": name, "tracer": t, "region": r,
                              "safov": describe(S[t][ka]), "lafov": describe(L[t][kb]), **c})
    C = pd.DataFrame(comps)
    C["p_holm"] = np.nan
    for (cn, r), g in C.groupby(["contrast", "region"]):
        C.loc[g.index, "p_holm"] = holm(g.p.values)
    C.to_csv(OUT / "safov_vs_lafov.csv", index=False)

    lines = []
    for t in trs:
        sub = C[(C.contrast == "selected") & (C.tracer == t)].set_index("region")
        ks, kl = sel[("SAFOV", t, "overall", DELTA)], sel[("LAFOV", t, "overall", DELTA)]
        lines.append(rf"\multirow{{3}}{{*}}{{{TEXNAME[t]}}} & SAFOV: {describe(S[t][ks], True)} & "
                     + " & ".join(f"{sub.loc[r, 'mape_a']:.1f}" for r in REGIONS) + r" \\")
        lines.append(rf" & LAFOV: {describe(L[t][kl], True)} & "
                     + " & ".join(f"{sub.loc[r, 'mape_b']:.1f}" for r in REGIONS) + r" \\")
        lines.append(r" & \textit{Difference (SAFOV $-$ LAFOV)} & "
                     + " & ".join(fdiff(sub.loc[r]) for r in REGIONS) + r" \\")
        lines.append(r"\midrule")
    (TAB / "main_selected.tex").write_text("\n".join(lines[:-1]) + "\n")

    lines = []
    for cn, title in (("dyn30", "30-min dynamic only: SAFOV 5 passes vs LAFOV 30 min"),
                      ("dyn60", "60-min dynamic only: SAFOV 10 passes vs LAFOV 60 min")):
        lines.append(rf"\multicolumn{{5}}{{@{{}}l}}{{\textit{{{title}}}}} \\")
        for t in trs:
            sub = C[(C.contrast == cn) & (C.tracer == t)].set_index("region")
            lines.append(f"{TEXNAME[t]} & " + " & ".join(
                f"{sub.loc[r, 'mape_a']:.1f} vs {sub.loc[r, 'mape_b']:.1f}; {fdiff(sub.loc[r])}"
                for r in REGIONS) + r" \\")
        lines.append(r"\midrule")
    (TAB / "supp_equal_duration.tex").write_text("\n".join(lines[:-1]) + "\n")

    # ── 4. Delayed pass: best dyn vs best dyn+late (SAFOV), Holm across tracers ──
    dl = []
    for geom, G in (("SAFOV", S), ("LAFOV", L)):
        for t in trs:
            kd, kl_ = sel[(geom, t, "dyn", DELTA)], sel[(geom, t, "dyn+late", DELTA)]
            for r in REGIONS:
                dl.append({"geometry": geom, "tracer": t, "region": r, "dyn": describe(G[t][kd]),
                           "late": describe(G[t][kl_]), **contrast(G[t], kl_, G[t], kd, r)})
    D = pd.DataFrame(dl)
    D["p_holm"] = np.nan
    for (g_, r), g in D.groupby(["geometry", "region"]):
        D.loc[g.index, "p_holm"] = holm(g.p.values)
    D.to_csv(OUT / "delayed_vs_dynamic.csv", index=False)
    lines = []
    for t in trs:
        sub = D[(D.geometry == "SAFOV") & (D.tracer == t)].set_index("region")
        kd, kl_ = sel[("SAFOV", t, "dyn", DELTA)], sel[("SAFOV", t, "dyn+late", DELTA)]
        lines.append(rf"\multirow{{3}}{{*}}{{{TEXNAME[t]}}} & {describe(S[t][kd], True)} & "
                     + " & ".join(f"{sub.loc[r, 'mape_b']:.1f}" for r in REGIONS) + r" \\")
        lines.append(rf" & {describe(S[t][kl_], True)} & "
                     + " & ".join(f"{sub.loc[r, 'mape_a']:.1f}" for r in REGIONS) + r" \\")
        lines.append(r" & \textit{Difference (delayed $-$ dynamic only)} & "
                     + " & ".join(fdiff(sub.loc[r]) for r in REGIONS) + r" \\")
        lines.append(r"\midrule")
    (TAB / "supp_delayed_vs_dynamic.tex").write_text("\n".join(lines[:-1]) + "\n")

    # ── 5. Selected-protocol summary: MAPE, median RE (IQR), |error| Gy ──────
    summ = []
    for geom, G in (("SAFOV", S), ("LAFOV", L)):
        for t in trs:
            k = sel[(geom, t, "overall", DELTA)]
            d = G[t][k]
            for r in REGIONS + EXTRA:
                re, ag = d["re0"][r], np.abs(d["abs_gy"][r])
                summ.append({"geometry": geom, "tracer": t, "region": r, "protocol": describe(d),
                             "mape": d["mape"][r], "median_re": np.median(re),
                             "re_q1": np.percentile(re, 25), "re_q3": np.percentile(re, 75),
                             "median_abs_gy": np.median(ag), "abs_gy_q1": np.percentile(ag, 25),
                             "abs_gy_q3": np.percentile(ag, 75), "median_true_gy": np.median(d["gt_gy"][r])})
    SM = pd.DataFrame(summ)
    SM.to_csv(OUT / "selected_summary.csv", index=False)
    lines = []
    for t in trs:
        sub = SM[(SM.geometry == "SAFOV") & (SM.tracer == t)].set_index("region")
        for i, r in enumerate(REGIONS + EXTRA):
            x = sub.loc[r]
            lead = rf"\multirow{{7}}{{*}}{{{TEXNAME[t]}}}" if i == 0 else ""
            lines.append(f"{lead} & {LABEL[r]} & {x.median_true_gy:.2f} & {x.mape:.1f} & "
                         f"{x.median_re:+.1f} ({x.re_q1:+.1f}, {x.re_q3:+.1f}) & "
                         f"{x.median_abs_gy:.3f} ({x.abs_gy_q1:.3f}, {x.abs_gy_q3:.3f})" + r" \\")
        lines.append(r"\midrule")
    (TAB / "supp_selected_summary.tex").write_text("\n".join(lines[:-1]) + "\n")

    # ── 6. Selection sensitivity (δ = 0, 5, 10) ──────────────────────────────
    lines = []
    for t in trs:
        cells = [describe(S[t][sel[("SAFOV", t, "overall", d_)]], True) for d_ in DELTAS]
        lines.append(f"{TEXNAME[t]} & " + " & ".join(cells) + r" \\")
    (TAB / "supp_selection_sensitivity.tex").write_text("\n".join(lines) + "\n")

    # ── 7. PET-to-therapy interval: selected SAFOV and LAFOV protocols ───────
    iv = []
    for geom, G in (("SAFOV", S), ("LAFOV", L)):
        for t in trs:
            k = sel[(geom, t, "overall", DELTA)]
            d = G[t][k]
            for r in REGIONS:
                e0 = np.abs(d["re"][0][r])
                for dt in d["dts"]:
                    e = d["re"][dt][r]
                    lo, hi = boot(np.abs(e))
                    row = {"geometry": geom, "tracer": t, "region": r, "delta_t": dt,
                           "protocol": describe(d), "mape": np.abs(e).mean(), "lo": lo, "hi": hi,
                           "bias": e.mean(), "median_re": np.median(e)}
                    if dt:
                        c = np.abs(e) - e0
                        clo, chi = boot(c)
                        row |= {"diff": c.mean(), "ci_lo": clo, "ci_hi": chi, "p": wil(np.abs(e), e0)}
                    iv.append(row)
    IV = pd.DataFrame(iv)
    IV["p_holm"] = np.nan
    m = IV.delta_t > 0
    for (g_, r, dt), g in IV[m].groupby(["geometry", "region", "delta_t"]):
        IV.loc[g.index, "p_holm"] = holm(g.p.values)        # Holm across tracers (TDT)
    IV.to_csv(OUT / "interval.csv", index=False)
    lines = []
    for t in trs:
        sub = IV[(IV.geometry == "SAFOV") & (IV.tracer == t)]
        for i, dt in enumerate(sorted(sub.delta_t.unique())):
            lead = rf"\multirow{{7}}{{*}}{{{TEXNAME[t]}}}" if i == 0 else ""
            cells = []
            for r in REGIONS:
                x = sub[(sub.region == r) & (sub.delta_t == dt)].iloc[0]
                mark = r"$^{\ast}$" if dt and x.p_holm < 0.05 else ""
                cells.append(f"{x.mape:.1f}{mark} ({x.bias:+.1f})")
            lines.append(f"{lead} & {dt} & " + " & ".join(cells) + r" \\")
        lines.append(r"\midrule")
    (TAB / "supp_interval.tex").write_text("\n".join(lines[:-1]) + "\n")

    # ── 8. Delayed-pass placement (Stage B) ──────────────────────────────────
    pl = []
    for tname, t, *_ in TRACERS:
        for line in (RES_ROOT / tname / "best_selections.jsonl").open():
            r = json.loads(line)
            pl.append({"tracer": t, "n_passes": r["n_passes"], "criterion": r["criterion"],
                       "late_start_h": r["late_start_h"]})
    PL = pd.DataFrame(pl)
    PL.to_csv(OUT / "delayed_placement.csv", index=False)
    lines = []
    for t in trs:
        sub = PL[PL.tracer == t].pivot(index="n_passes", columns="criterion", values="late_start_h")
        lines.append(f"{TEXNAME[t]} & " + " & ".join(
            f"{sub.loc[n, 'D']:.1f}/{sub.loc[n, 'A']:.1f}/{sub.loc[n, 'L']:.1f}" for n in range(1, 11)) + r" \\")
    (TAB / "supp_placement.tex").write_text("\n".join(lines) + "\n")

    # ── 9. Noise coefficients, all tracers ───────────────────────────────────
    lines = []
    for tname, t, *_ in TRACERS:
        a = json.load((RES_ROOT / tname / "run_settings.json").open())["noise"]["alpha"]
        a_l = _tdt.noise_config(t)["alpha"]                       # LAFOV α (same compartments)
        lines.append(f"{TEXNAME[t]} & " + " & ".join(
            f"{a_l[k]:.4f} / {a[k]:.4f}" for k in ("SG", "Kidney", "Tumor1", "Rest+Blood")) + r" \\")
    (TAB / "supp_alpha.tex").write_text("\n".join(lines) + "\n")

    # ── 10. Parameter errors, equal-duration SAFOV vs LAFOV (mechanism) ──────
    PNAMES = None
    prow = []
    for t in trs:
        for dur, n in ((30, 5), (60, 10)):
            l_ = rank(L[t], DELTA, [k for k in L[t] if k[0] == "dyn" and L[t][k]["dur"] == dur])[0]
            s_ = next(k for k in S[t] if k[0] == "dyn" and S[t][k]["n_passes"] == n)
            for geom, root, k in (("SAFOV", SAFOV_ROOT, s_), ("LAFOV", LAFOV_ROOT, l_)):
                tname = next(x[0] for x in TRACERS if x[1] == t)
                recs = [json.loads(x) for x in (root / k[0] / tname / k[1] / "cgn_patients.jsonl").open()]
                PNAMES = PNAMES or list(recs[0]["fitted_params"])
                row = {"tracer": t, "dur": dur, "geometry": geom}
                for pn in PNAMES:
                    row[pn] = float(np.mean([abs(np.log(r["fitted_params"][pn] / r["gt_params"][pn]))
                                             for r in recs]))
                prow.append(row)
    PE = pd.DataFrame(prow)
    PE.to_csv(OUT / "param_errors_equal_duration.csv", index=False)
    lines = []
    for t in trs:
        for dur in (30, 60):
            sub = PE[(PE.tracer == t) & (PE.dur == dur)].set_index("geometry")
            lead = rf"\multirow{{2}}{{*}}{{{TEXNAME[t]}}}" if dur == 30 else ""
            lines.append(f"{lead} & {dur} & " + " & ".join(
                f"{sub.loc['SAFOV', pn]:.3f} / {sub.loc['LAFOV', pn]:.3f}" for pn in PNAMES) + r" \\")
        lines.append(r"\midrule")
    (TAB / "supp_param_errors.tex").write_text("\n".join(lines[:-1]) + "\n")
    (OUT / "param_names.json").write_text(json.dumps(PNAMES))

    # ── Main table (SAFOV only): best dynamic-only and best dynamic + delayed ─
    lines = []
    for t in trs:
        ksel = sel[("SAFOV", t, "overall", DELTA)]
        for i, k in enumerate((sel[("SAFOV", t, "dyn", DELTA)], sel[("SAFOV", t, "dyn+late", DELTA)])):
            r = FULL[(FULL.tracer == t) & (FULL["mode"] == k[0]) & (FULL.protocol == k[1])].iloc[0]
            mark = r"$^{\dagger}$" if k == ksel else ""
            lead = rf"\multirow{{2}}{{*}}{{{TEXNAME[t]}}}" if i == 0 else ""
            lines.append(f"{lead} & {describe(S[t][k], True)}{mark} & "
                         + " & ".join(fci(r[f"{g}_mape"], r[f"{g}_lo"], r[f"{g}_hi"]) for g in REGIONS) + r" \\")
        lines.append(r"\midrule")
    (TAB / "main_selected_safov.tex").write_text("\n".join(lines[:-1]) + "\n")

    # ── 11. Release-rate errors, SAFOV dynamic only: population mean vs data ─
    LAM = ["lambdaRel_Kidney", "lambdaRel_SG", "lambdaRel_Tumor1", "lambdaRel_TumorRest"]
    lrow = []
    for tname, t, *_ in TRACERS:
        ks = sel[("SAFOV", t, "overall", DELTA)]
        cases = [("1 pass", next(k for k in S[t] if k[0] == "dyn" and S[t][k]["n_passes"] == 1)),
                 ("4 passes", next(k for k in S[t] if k[0] == "dyn" and S[t][k]["n_passes"] == 4)),
                 ("10 passes", next(k for k in S[t] if k[0] == "dyn" and S[t][k]["n_passes"] == 10))]
        ref = None
        for lab, k in cases:
            recs = [json.loads(x) for x in (SAFOV_ROOT / k[0] / tname / k[1] / "cgn_patients.jsonl").open()]
            if ref is None:                              # population (geometric) mean of the truth
                ref = {pn: np.exp(np.mean([np.log(r["gt_params"][pn]) for r in recs])) for pn in LAM}
                lrow.append({"tracer": t, "case": "population mean", "protocol": "--",
                             **{pn: float(np.mean([abs(np.log(ref[pn] / r["gt_params"][pn])) for r in recs]))
                                for pn in LAM}})
            lrow.append({"tracer": t, "case": lab, "protocol": describe(S[t][k], True),
                         **{pn: float(np.mean([abs(np.log(r["fitted_params"][pn] / r["gt_params"][pn]))
                                               for r in recs])) for pn in LAM}})
    LR = pd.DataFrame(lrow)
    LR.to_csv(OUT / "release_rate_errors.csv", index=False)
    lines = []
    for t in trs:
        sub = LR[LR.tracer == t]
        for i, (_, r) in enumerate(sub.iterrows()):
            lead = rf"\multirow{{{len(sub)}}}{{*}}{{{TEXNAME[t]}}}" if i == 0 else ""
            lab = "Population mean (no data)" if r.case == "population mean" else r.protocol
            lines.append(f"{lead} & {lab} & " + " & ".join(f"{r[pn]:.3f}" for pn in LAM) + r" \\")
        lines.append(r"\midrule")
    (TAB / "supp_release_rates.tex").write_text("\n".join(lines[:-1]) + "\n")

    # ── Numbers for the text ─────────────────────────────────────────────────
    for t in trs:
        ks, kl = sel[("SAFOV", t, "overall", DELTA)], sel[("LAFOV", t, "overall", DELTA)]
        num[t] = {"safov_selected": describe(S[t][ks]), "lafov_selected": describe(L[t][kl]),
                  "safov_mape": {r: round(S[t][ks]["mape"][r], 1) for r in REGIONS + EXTRA},
                  "lafov_mape": {r: round(L[t][kl]["mape"][r], 1) for r in REGIONS + EXTRA},
                  "safov_dyn_best": describe(S[t][sel[("SAFOV", t, "dyn", DELTA)]]),
                  "safov_late_best": describe(S[t][sel[("SAFOV", t, "dyn+late", DELTA)]]),
                  "dyn_by_passes": {r: [round(S[t][next(k for k in S[t] if k[0] == "dyn"
                                                         and S[t][k]["n_passes"] == n)]["mape"][r], 1)
                                        for n in range(1, 11)] for r in REGIONS}}
    (OUT / "numbers.json").write_text(json.dumps(num, indent=1, ensure_ascii=False))

    # ═════════════════════════════ Figures ═══════════════════════════════════
    # Fig. 2: MAPE vs passes, all tracers × regions; LAFOV selected as reference line
    fig, axs = plt.subplots(5, 4, figsize=(13, 13.5), layout="constrained", sharex=True)
    for i, t in enumerate(trs):
        E = S[t]
        ks, kl = sel[("SAFOV", t, "overall", DELTA)], sel[("LAFOV", t, "overall", DELTA)]
        dyn = {E[k]["n_passes"]: k for k in E if k[0] == "dyn"}
        # dyn+late line: placement criterion of the selected protocol (L if dynamic-only selected)
        crit = E[ks]["criteria"].split(",")[0] if ks[0] == "dyn+late" else "L"
        late = {}
        for k in E:
            if k[0] == "dyn+late" and crit in E[k]["criteria"].split(","):
                late[E[k]["n_passes"]] = k
        for j, r in enumerate(REGIONS):
            ax = axs[i, j]
            for keys, col, lab, off in ((dyn, C_DYN, "SAFOV dynamic only", -0.12),
                                        (late, C_LATE, "SAFOV dynamic + delayed pass", 0.12)):
                n = sorted(keys)
                mm = np.array([E[keys[x]]["mape"][r] for x in n])
                ci = np.array([boot(E[keys[x]]["err"][r]) for x in n])
                ax.errorbar(np.array(n) + off, mm, yerr=[mm - ci[:, 0], ci[:, 1] - mm], fmt="-o", ms=4,
                            lw=1.8, color=col, elinewidth=0.9, capsize=0, label=lab)
            off = 0.12 if ks[0] == "dyn+late" else -0.12
            ax.plot(E[ks]["n_passes"] + off, E[ks]["mape"][r], "o", ms=12, mfc="none", mec=TEXT, mew=1.2,
                    label="SAFOV selected protocol")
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
    fig.legend(h, l, loc="outside upper center", ncol=4, frameon=False, fontsize=9)
    fig.savefig(FIG / "fig_mape_vs_passes.png", dpi=200)
    plt.close(fig)

    # Fig. 3: SAFOV vs LAFOV selected protocols, paired differences
    fig, axs = plt.subplots(1, 4, figsize=(13, 3.6), layout="constrained")
    for j, r in enumerate(REGIONS):
        ax = axs[j]
        sub = C[(C.contrast == "selected") & (C.region == r)].set_index("tracer").loc[trs]
        x = np.arange(len(trs))
        ax.errorbar(x, sub["diff"], yerr=[sub["diff"] - sub.ci_lo, sub.ci_hi - sub["diff"]], fmt="none",
                    ecolor=TEXT2, elinewidth=1.2, capsize=0)
        for xi, (t, row) in zip(x, sub.iterrows()):
            filled = row.p_holm < 0.05
            ax.plot(xi, row["diff"], "o", ms=8, color=C_TRACER[t], mfc=C_TRACER[t] if filled else "white",
                    mew=1.8)
        ax.axhline(0, color="#999999", lw=1)
        ax.axhspan(-DELTA, DELTA, color="#f2f2f2", zorder=0)
        ax.set_xticks(x, [UNI[t] for t in trs])
        ax.set_title(LABEL[r], fontsize=11, color=TEXT)
        style(ax)
    axs[0].set_ylabel("MAPE difference, SAFOV − LAFOV\n(percentage points)", color=TEXT2, fontsize=9)
    fig.legend([plt.Line2D([], [], ls="", marker="o", color=TEXT2, mfc=TEXT2, ms=7),
                plt.Line2D([], [], ls="", marker="o", color=TEXT2, mfc="white", mew=1.8, ms=7),
                matplotlib.patches.Patch(color="#f2f2f2")],
               ["Holm-adjusted P < 0.05", "Not significant", "±5-point equivalence margin"],
               loc="outside upper center", ncol=3, frameon=False, fontsize=9)
    fig.savefig(FIG / "fig_safov_vs_lafov.png", dpi=200)
    plt.close(fig)

    # Fig. 4: interval, selected SAFOV protocol per tracer
    fig, axs = plt.subplots(1, 4, figsize=(13, 3.6), layout="constrained", sharex=True)
    for j, r in enumerate(REGIONS):
        ax = axs[j]
        for t in trs:
            sub = IV[(IV.geometry == "SAFOV") & (IV.tracer == t) & (IV.region == r)].sort_values("delta_t")
            ax.plot(sub.delta_t, sub.mape, "-o", ms=4.5, lw=1.8, color=C_TRACER[t], label=UNI[t])
            ax.fill_between(sub.delta_t, sub.lo, sub.hi, color=C_TRACER[t], alpha=0.12, lw=0)
        ax.set_xticks(sorted(IV.delta_t.unique()))
        ax.set_xlabel("PET-to-therapy interval (days)", color=TEXT2, fontsize=9)
        ax.set_title(LABEL[r], fontsize=11, color=TEXT)
        ax.set_ylim(bottom=0)
        style(ax)
    axs[0].set_ylabel("Dose MAPE (%)", color=TEXT2, fontsize=9)
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, loc="outside upper center", ncol=5, frameon=False, fontsize=9,
               title="Selected SAFOV protocol", title_fontsize=9)
    fig.savefig(FIG / "fig_interval.png", dpi=200)
    plt.close(fig)

    # Supp: Stage B criterion curves (normalized), rows tracers, cols criteria
    fig, axs = plt.subplots(5, 3, figsize=(12, 13), layout="constrained")
    cmap = plt.get_cmap("Blues")
    for i, (tname, t, *_) in enumerate(TRACERS):
        sb = pd.read_csv(RES_ROOT / tname / "stage_b_scores.csv")
        for j, crit in enumerate(("D", "A", "L")):
            ax = axs[i, j]
            for n in range(1, 11):
                g = sb[(sb.n_passes == n) & (sb.criterion == crit)].sort_values("start_h")
                y = g.score.values
                y = (y - y.min()) / (np.ptp(y) or 1) if crit == "D" else (y.max() - y) / (np.ptp(y) or 1)
                ax.plot(g.start_h, y, color=cmap(0.3 + 0.07 * n), lw=1.2,
                        label=f"{n}" if (i == 0 and j == 0) else None)
                b = g.start_h.values[np.argmax(y)]
                ax.plot(b, 1.0, "v", color=cmap(0.3 + 0.07 * n), ms=5)
            style(ax)
            if i == 0:
                ax.set_title(f"{crit}-optimality", fontsize=11, color=TEXT)
            if j == 0:
                ax.set_ylabel(f"{UNI[t]}\nRelative criterion value", color=TEXT2, fontsize=9)
            if i == 4:
                ax.set_xlabel("Delayed-pass start (h p.i.)", color=TEXT2, fontsize=9)
    fig.legend(loc="outside upper center", ncol=10, frameon=False, fontsize=9, title="Dynamic passes")
    fig.savefig(FIG / "supp_stage_b.png", dpi=180)
    plt.close(fig)

    # Supp: bed fractions of RTB and RoB across the 500 validation patients
    import safov_config as scfg
    fr = {"TumorRest": [], "Rest+Blood": []}
    for i in range(N):
        f = scfg.bed_fractions("validation", i)
        for k in fr:
            fr[k].append(f[k])
    fig, axs = plt.subplots(1, 2, figsize=(11, 3.4), layout="constrained", sharey=True)
    for ax, (k, lab) in zip(axs, (("TumorRest", "Remaining tumor burden"), ("Rest+Blood", "Remainder of body + blood"))):
        a = np.array(fr[k])
        ax.boxplot([a[:, b] for b in range(a.shape[1])], widths=0.5, showfliers=False,
                   medianprops={"color": C_DYN, "lw": 2}, boxprops={"color": TEXT2},
                   whiskerprops={"color": TEXT2}, capprops={"color": TEXT2})
        ax.set_xticks(range(1, 7), [f"B{b}" for b in range(1, 7)])
        ax.set_title(lab, fontsize=11, color=TEXT)
        style(ax)
    axs[0].set_ylabel("Fraction in bed position", color=TEXT2, fontsize=9)
    fig.savefig(FIG / "supp_bed_fractions.png", dpi=180)
    plt.close(fig)

    print(f"\n→ {OUT}\n→ {TAB}\n→ {FIG}")


if __name__ == "__main__":
    main()
