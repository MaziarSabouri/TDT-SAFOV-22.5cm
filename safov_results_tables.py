"""Results tables, statistics and figure of the SAFOV dosimetry (one tracer).

Reads cgn_results_SAFOV/<dyn|dyn+late>/<tracer>/<protocol>/dosimetry_patients.jsonl
and writes to results_SAFOV/<tracer>/paper/:
  mape_table.csv / mape_table.tex   MAPE [95% bootstrap CI] per protocol and region (ΔT = 0)
  ranking.txt                       TDT protocol-selection procedure, step by step
  tests_passes.csv                  dynamic only, N vs N+1 passes (Wilcoxon, Holm)
  tests_late.csv                    dynamic + delayed vs dynamic only, same N (Wilcoxon, Holm)
  mape_vs_passes.png                MAPE vs number of passes, both modes
  interval_table.csv / .tex         best dyn and best dyn+late protocol vs PET-to-therapy
                                    interval ΔT (true tumour volumes grown; prediction not)
  mape_vs_interval.png              MAPE vs ΔT for those two protocols

Usage:  python safov_results_tables.py [--tracer 68Ga] [--margin 5]
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

import safov_config as scfg

REGIONS = ["Kidney", "SG", "TumorRest", "Tumor1"]          # clinical priority order
LABEL = {"Kidney": "Kidneys", "SG": "Salivary glands", "TumorRest": "RTB", "Tumor1": "Primary tumor"}
C_DYN, C_LATE = "#257de0", "#f47230"
N_BOOT, SEED = 2000, 20240601


def holm(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, float)
    order = np.argsort(p)
    adj = np.empty_like(p)
    run = 0.0
    for r, i in enumerate(order):
        run = max(run, (len(p) - r) * p[i])
        adj[i] = min(1.0, run)
    return adj


# protocol arms in these tables (default arm A: N passes from injection)
ANALYSIS_ARMS: list[str] = [a.strip() for a in os.environ.get("SAFOV_ANALYSIS_ARMS", "A").split(",")]


def load(tracer: str) -> dict:
    out = {}
    for mode in ("dyn", "dyn+late"):
        root = scfg.CGN_ROOT / mode / tracer
        for f in sorted(root.glob("*/dosimetry_patients.jsonl")):
            recs = sorted(map(json.loads, f.open()), key=lambda r: r["patient_idx"])
            r0 = recs[0]
            if r0.get("arm", "A") not in ANALYSIS_ARMS:
                continue
            out[(mode, f.parent.name)] = {
                "n_passes": int(r0["n_passes"]),
                "late_h": r0.get("late_start_h"),
                "criteria": ",".join(r0.get("criteria", [])) or "-",
                "patients": [r["patient_idx"] for r in recs],
                "err": {k: np.abs([r["dosimetry"]["rel_error_%"][k] for r in recs]) for k in REGIONS},
                "bias": {k: np.mean([r["dosimetry"]["rel_error_%"][k] for r in recs]) for k in REGIONS},
                "err_dt": {int(dt): {k: np.array([r["dosimetry"]["rel_error_by_delta_t_%"][dt][k]
                                                 for r in recs]) for k in REGIONS}
                           for dt in recs[0]["dosimetry"]["rel_error_by_delta_t_%"]},
            }
    pats = {tuple(v["patients"]) for v in out.values()}
    if len(pats) != 1:
        raise RuntimeError("protocols do not share the same patients")
    return out


def boot_ci(x: np.ndarray, rng) -> tuple[float, float]:
    idx = rng.integers(0, len(x), (N_BOOT, len(x)))
    m = x[idx].mean(1)
    return float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))


def burden(key) -> tuple:
    return (key[0] == "dyn+late", int(key[1][1:3]), key[1])


def rank(E: dict, margin: float, cand: list | None = None) -> tuple[tuple, list[str]]:
    log, cand = [], list(E) if cand is None else list(cand)
    for reg in REGIONS:
        mape = {k: E[k]["err"][reg].mean() for k in cand}
        best = min(cand, key=mape.get)
        others = [k for k in cand if k != best]
        p = holm([wilcoxon(E[k]["err"][reg], E[best]["err"][reg]).pvalue for k in others])
        excl = [k for k, q in zip(others, p) if q < 0.05 and mape[k] - mape[best] >= margin]
        cand = [k for k in cand if k not in excl]
        log.append(f"{LABEL[reg]}: best {best[0]}/{best[1]} (MAPE {mape[best]:.1f}%); "
                   f"excluded {len(excl)}: " + ", ".join(f"{m}/{p}" for m, p in excl))
    cand.sort(key=burden)
    log.append("Remaining, by burden: " + ", ".join(f"{m}/{p}" for m, p in cand))
    log.append(f"SELECTED: {cand[0][0]}/{cand[0][1]}")
    return cand[0], log


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tracer", default="68Ga")
    ap.add_argument("--margin", type=float, default=5.0)
    a = ap.parse_args()
    tracer = next(t[0] for t in scfg.TRACERS if t[1] == a.tracer)
    E = load(tracer)
    out = scfg.RESULTS_ROOT / tracer / f"paper{scfg.tdt.RESULTS_SUFFIX}"
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    n = len(next(iter(E.values()))["patients"])

    # ── MAPE table ────────────────────────────────────────────────────────────
    rows = []
    for key in sorted(E, key=burden):
        v = E[key]
        row = {"mode": key[0], "protocol": key[1], "n_passes": v["n_passes"],
               "dyn_min": 6 * v["n_passes"], "criteria": v["criteria"], "late_h": v["late_h"]}
        for reg in REGIONS:
            lo, hi = boot_ci(v["err"][reg], rng)
            row |= {f"{reg}_mape": v["err"][reg].mean(), f"{reg}_lo": lo, f"{reg}_hi": hi,
                    f"{reg}_bias": v["bias"][reg]}
        rows.append(row)
    T = pd.DataFrame(rows)
    T.to_csv(out / "mape_table.csv", index=False)

    sel, log = rank(E, a.margin)
    sel0, _ = rank(E, 0.0)
    log.append(f"(margin 0: {sel0[0]}/{sel0[1]})")
    (out / "ranking.txt").write_text("\n".join(log) + "\n")
    print("\n".join(log))

    # LaTeX rows
    tex = []
    for _, r in T.iterrows():
        prot = f"{r.n_passes} ({r.dyn_min} min)"
        late = "--" if r["mode"] == "dyn" else f"{r.late_h:.1f} ({r.criteria})"
        cells = [f"{r[f'{g}_mape']:.1f} [{r[f'{g}_lo']:.1f}, {r[f'{g}_hi']:.1f}]" for g in REGIONS]
        star = r"$^{\ast}$" if (r["mode"], r["protocol"]) == sel else ""
        tex.append(f"{prot}{star} & {late} & " + " & ".join(cells) + r" \\")
    (out / "mape_table.tex").write_text("\n".join(tex) + "\n")

    # ── Paired tests ──────────────────────────────────────────────────────────
    dyn = {E[k]["n_passes"]: k for k in E if k[0] == "dyn"}
    late = {}
    for k in E:                                          # one dyn+late per N: the L-optimal one
        if k[0] == "dyn+late" and "L" in E[k]["criteria"].split(","):
            late[E[k]["n_passes"]] = k
    res = []
    for reg in REGIONS:
        for name, pairs in (("passes", [(dyn[i + 1], dyn[i]) for i in sorted(dyn) if i + 1 in dyn]),
                            ("late", [(late[i], dyn[i]) for i in sorted(late) if i in dyn])):
            ps, recs = [], []
            for k1, k0 in pairs:
                d = E[k1]["err"][reg] - E[k0]["err"][reg]
                lo, hi = boot_ci(d, rng)
                ps.append(wilcoxon(E[k1]["err"][reg], E[k0]["err"][reg]).pvalue)
                recs.append({"test": name, "region": reg, "a": k1[1], "b": k0[1],
                             "n_passes": E[k1]["n_passes"], "delta_mape": d.mean(),
                             "ci_lo": lo, "ci_hi": hi})
            for r_, p_, q_ in zip(recs, ps, holm(ps)):
                res.append(r_ | {"p": p_, "p_holm": q_})
    R = pd.DataFrame(res)
    R[R.test == "passes"].to_csv(out / "tests_passes.csv", index=False)
    R[R.test == "late"].to_csv(out / "tests_late.csv", index=False)
    print(R[R.p_holm < 0.05].round(3).to_string())

    # ── PET-to-therapy interval (TDT: best dyn and best dyn+late protocol) ────
    best_late, _ = rank(E, a.margin, [k for k in E if k[0] == "dyn+late"])
    best_dyn = sel if sel[0] == "dyn" else rank(E, a.margin, [k for k in E if k[0] == "dyn"])[0]
    dts = sorted(E[sel]["err_dt"])
    irows = []
    for key in (best_dyn, best_late):
        for reg in REGIONS:
            e0 = np.abs(E[key]["err_dt"][0][reg])
            recs, ps = [], []
            for dt in dts:
                e = E[key]["err_dt"][dt][reg]
                lo, hi = boot_ci(np.abs(e), rng)
                d = np.abs(e) - e0
                dlo, dhi = boot_ci(d, rng) if dt else (0.0, 0.0)
                p_ = wilcoxon(np.abs(e), e0).pvalue if dt else np.nan
                recs.append({"mode": key[0], "protocol": key[1], "region": reg, "delta_t_d": dt,
                             "mape": np.abs(e).mean(), "lo": lo, "hi": hi, "bias": e.mean(),
                             "median_re": np.median(e), "delta_vs_0": d.mean(),
                             "delta_lo": dlo, "delta_hi": dhi, "p": p_})
                if dt:
                    ps.append(p_)
            adj = iter(holm(ps))
            for r_ in recs:
                r_["p_holm"] = next(adj) if r_["delta_t_d"] else np.nan
            irows += recs
    I = pd.DataFrame(irows)
    I.to_csv(out / "interval_table.csv", index=False)
    tex = []
    for key in (best_dyn, best_late):
        sub = I[(I["mode"] == key[0]) & (I.protocol == key[1])]
        for dt in dts:
            cells = []
            for reg in REGIONS:
                r_ = sub[(sub.region == reg) & (sub.delta_t_d == dt)].iloc[0]
                mark = r"$^{\dagger}$" if dt and r_.p_holm < 0.05 else ""
                cells.append(f"{r_.mape:.1f}{mark} ({r_.bias:+.1f})")
            tex.append(f"{key[1].replace('_', ' ')} & {dt} & " + " & ".join(cells) + r" \\")
        tex.append(r"\midrule")
    (out / "interval_table.tex").write_text("\n".join(tex[:-1]) + "\n")
    print(I[I.region.isin(["Tumor1", "TumorRest"])][["protocol", "region", "delta_t_d", "mape", "bias",
                                                     "delta_vs_0", "p_holm"]].round(3).to_string())

    fig, axs = plt.subplots(1, 4, figsize=(13, 3.2), layout="constrained", sharex=True)
    for ax, reg in zip(axs, REGIONS):
        for key, color, lab in ((best_dyn, C_DYN, f"Dynamic only ({E[best_dyn]['n_passes']} passes)"),
                                (best_late, C_LATE, f"Dynamic + delayed ({E[best_late]['n_passes']} pass"
                                 f"{'es' if E[best_late]['n_passes'] > 1 else ''} + {E[best_late]['late_h']:.1f} h)")):
            sub = I[(I["mode"] == key[0]) & (I.protocol == key[1]) & (I.region == reg)]
            ax.errorbar(sub.delta_t_d, sub.mape, yerr=[sub.mape - sub.lo, sub.hi - sub.mape], fmt="-o",
                        ms=5, lw=2, color=color, elinewidth=1, capsize=0, label=lab)
        ax.set_title(LABEL[reg], fontsize=10, color="#191919")
        ax.set_xticks(dts)
        ax.set_xlabel("PET-to-therapy interval (days)", color="#666666")
        ax.set_ylim(bottom=0)
        ax.grid(axis="y", color="#e6e6e6", lw=0.8)
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_color("#999999")
        ax.tick_params(colors="#666666")
    axs[0].set_ylabel("Dose MAPE (%)", color="#666666")
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, loc="outside upper center", ncol=2, frameon=False, fontsize=9)
    fig.savefig(out / "mape_vs_interval.png", dpi=200)
    plt.close(fig)

    # ── Figure ────────────────────────────────────────────────────────────────
    fig, axs = plt.subplots(1, 4, figsize=(13, 3.4), layout="constrained", sharex=True)
    for ax, reg in zip(axs, REGIONS):
        for mode, color, lab in (("dyn", C_DYN, "Dynamic only"), ("dyn+late", C_LATE, "Dynamic + delayed pass")):
            keys = dyn if mode == "dyn" else late
            N = sorted(keys)
            m = [T.loc[(T["mode"] == mode) & (T.protocol == keys[i][1]), f"{reg}_mape"].item() for i in N]
            lo = [T.loc[(T["mode"] == mode) & (T.protocol == keys[i][1]), f"{reg}_lo"].item() for i in N]
            hi = [T.loc[(T["mode"] == mode) & (T.protocol == keys[i][1]), f"{reg}_hi"].item() for i in N]
            x = np.array(N) + (0.12 if mode == "dyn+late" else -0.12)
            ax.errorbar(x, m, yerr=[np.subtract(m, lo), np.subtract(hi, m)], fmt="-o", ms=5, lw=2,
                        color=color, elinewidth=1, capsize=0, label=lab)
        for k in E:                                      # D-optimal variants where they differ
            if k[0] == "dyn+late" and k not in late.values():
                ax.plot(E[k]["n_passes"] + 0.12, E[k]["err"][reg].mean(), "D", ms=6, mfc="white",
                        mec=C_LATE, mew=1.5, label="_d")
        s = T.loc[(T["mode"] == sel[0]) & (T.protocol == sel[1])]
        ax.plot(s.n_passes.item() + (0.12 if sel[0] == "dyn+late" else -0.12), s[f"{reg}_mape"].item(),
                "o", ms=13, mfc="none", mec="#191919", mew=1.2, label="_sel")
        ax.set_title(LABEL[reg], fontsize=10, color="#191919")
        ax.set_xticks(range(1, 11))
        ax.set_xlabel("Dynamic passes (×6 min)", color="#666666")
        ax.set_ylim(bottom=0)
        ax.grid(axis="y", color="#e6e6e6", lw=0.8)
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_color("#999999")
        ax.tick_params(colors="#666666")
    axs[0].set_ylabel("Dose MAPE (%)", color="#666666")
    h, l = axs[0].get_legend_handles_labels()
    h += [plt.Line2D([], [], ls="", marker="D", mfc="white", mec=C_LATE, mew=1.5),
          plt.Line2D([], [], ls="", marker="o", ms=11, mfc="none", mec="#191919")]
    l += ["Delayed pass placed by D-optimality (where different)", "Selected protocol"]
    fig.legend(h, l, loc="outside upper center", ncol=4, frameon=False, fontsize=9)
    fig.savefig(out / "mape_vs_passes.png", dpi=200)
    print(f"→ {out}  (n = {n})")


if __name__ == "__main__":
    main()
