"""SAFOV delayed-pass information and CRLB from the end of the dynamic passes to 7 days.

Supplementary analysis to safov_protocol_optimization.py; it changes no
selection and no downstream result.  Same design cohort, per-bed observation
model, measured α, L weights and FIM code, but the delayed whole-body pass
start is searched up to LATE_WINDOW_MAX_H = 168 h for every tracer (instead of
min(10 T½, 168 h)).  For every number of passes N:
  * D, A and L of N passes + delayed pass vs start, and the start each
    criterion selects in the 168-h window;
  * the CRLB (relative SD of every fitted parameter) vs start.
CRLB, A and L are undefined (NaN) where the FIM is not invertible — see
TDT-LAFOV/late_window_profiles.py: identifiable().

Output: results_late_window_SAFOV<geometry tag>/
    <tracer>/profiles.csv               one row per (N, start): scores + CRLB
    late_window_selections.csv          start per tracer × N × criterion:
                                        main (capped) vs 168-h window
    figures/crlb_168h_N<N>.pdf|png      CRLB vs start, one panel per tracer
    figures/efficiency_168h_N<N>.pdf|png

Usage:  python safov_late_window_profiles.py              (all N)
        SAFOV_LATE_N=6 python safov_late_window_profiles.py   (figures for N=6 only)
        SAFOV_GEOMETRY=22.5cm python safov_late_window_profiles.py
"""
from __future__ import annotations

import json
import os

import numpy as np
import pandas as pd

import safov_config as scfg
import safov_common as sc
import safov_geometry as sg
import safov_protocol_optimization as sop
from pycno.fitting.protocol_optimization import compute_optimality_criteria, criterion_score
import late_window_profiles as lwp        # TDT-LAFOV (shared plotting / CRLB code)

tdt = scfg.tdt
LATE_WINDOW_MAX_H: float = lwp.LATE_WINDOW_MAX_H     # 168 h, = LAFOV
OUT_ROOT = scfg.HERE / f"results_late_window_SAFOV{scfg.GEOM_TAG}"
CRIT = sop.PK_CRITERIA


def run_tracer(tracer_name: str, pet_rp: str, spect_rp: str) -> tuple[list[dict], dict]:
    gen = sc.make_generator(pet_rp, spect_rp)
    cohort = sc.design_cohort(gen)
    t_half = lwp.half_life_h(pet_rp)
    main_cap_h = scfg.late_start_max_h(pet_rp)
    bases = sg.base_protocols(arms=["A"])               # N passes from injection
    late_starts = sop.late_starts_needed(bases, LATE_WINDOW_MAX_H)
    sop._CTX.update(cohort=cohort, model_name=tdt.locate_sbml(),
                    noise=scfg.noise_config(pet_rp), late_max_h=LATE_WINDOW_MAX_H,
                    bases=bases, late_starts_min=late_starts)
    print(f"\n=== {tracer_name}: T½ = {t_half:.3g} h, main window ≤ {main_cap_h:.2f} h, "
          f"here ≤ {LATE_WINDOW_MAX_H:g} h ({len(cohort)} design patients) ===")

    n_params = len(tdt.FIT_PARAMS)
    grads = np.zeros((len(cohort), len(sop.DOSE_REGIONS), n_params))
    for i, g in sc.pmap(sop._sens_idx_worker, list(range(len(cohort))), "¹⁷⁷Lu dose gradients"):
        grads[i] = g
    W_L = sop._l_weight_matrix(grads)

    n_grid = scfg.N_PASSES_GRID
    fim_dyn = np.zeros((len(bases), n_params, n_params))
    fim_late = np.zeros((len(late_starts), n_params, n_params))
    for _, f_dyn, f_late in sc.pmap(sop._fim_worker, list(range(len(cohort))), "FIM 168 h"):
        fim_dyn += f_dyn
        fim_late += f_late
    fim_dyn /= len(cohort)
    fim_late /= len(cohort)

    main_path = scfg.RESULTS_ROOT / tracer_name / "best_selections.jsonl"
    main_sel = {(r["n_passes"], r["criterion"]): float(r["late_start_h"])
                for r in sc.read_jsonl(main_path)
                if r.get("arm", "A") == "A"} if main_path.exists() else {}

    rows, prof_rows, profiles = [], [], {}
    for k, n in enumerate(n_grid):
        starts = sg.late_start_grid_min(n, LATE_WINDOW_MAX_H)
        t_h = starts / 60.0
        fims = fim_dyn[k][None] + fim_late[np.searchsorted(late_starts, starts)]
        ok = lwp.identifiable(fims)
        crlb = lwp.crlb_from_fims(fims)
        crits = [compute_optimality_criteria(F, c_matrix=W_L) for F in fims]
        scores, sel_168, sel_main = {}, {}, {}
        for cid in CRIT:
            s = np.array([criterion_score(c, cid) for c in crits])
            if cid != "D":
                s[~ok] = np.nan
            scores[cid] = s
            j = lwp.best_index(s, cid)
            sel_168[cid] = float(t_h[j])
            m = main_sel.get((n, cid), np.nan)
            sel_main[cid] = m
            eff = lwp.efficiency(s, cid, n_params)
            rows.append({
                "tracer": tracer_name, "pet_rp": pet_rp, "geometry": scfg.GEOMETRY,
                "n_passes": n, "dyn_total_min": sg.dyn_end_min(n), "criterion": cid,
                "half_life_h": t_half, "main_window_max_h": main_cap_h,
                "main_start_h": m, "start_168h": float(t_h[j]),
                "start_168h_half_lives": float(t_h[j] / t_half),
                "activity_left_pct": float(100.0 * 2.0 ** (-t_h[j] / t_half)),
                "score_main": float(np.interp(m, t_h, s)), "score_168h": float(s[j]),
                "efficiency_main": float(np.interp(m, t_h, eff)),
            })
        for i, t in enumerate(t_h):
            prof_rows.append({"n_passes": n, "start_h": float(t),
                              **{f"score_{c}": float(scores[c][i]) for c in CRIT},
                              **{f"crlb_{p}": float(crlb[i, j]) for j, p in enumerate(tdt.FIT_PARAMS)}})
        profiles[n] = {"pet_rp": pet_rp, "t_h": t_h, "crlb": crlb, "scores": scores,
                       "sel_168": sel_168, "sel_main": sel_main, "main_cap_h": main_cap_h}
        print(f"  N={n:2d}: " + "  ".join(f"{c}: {sel_main[c]:.2f} h → {sel_168[c]:.2f} h"
                                         for c in CRIT))
    out = OUT_ROOT / tracer_name
    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(prof_rows).to_csv(out / "profiles.csv", index=False)
    return rows, profiles


def main() -> None:
    n_fig = [int(x) for x in os.environ.get("SAFOV_LATE_N", "").split(",") if x.strip()] \
        or list(scfg.N_PASSES_GRID)
    rows, by_n = [], {}
    for tracer_name, pet_rp, spect_rp in scfg.TRACERS:
        r, profs = run_tracer(tracer_name, pet_rp, spect_rp)
        rows += r
        for n, p in profs.items():
            by_n.setdefault(n, []).append(p)

    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame(rows)
    df.to_csv(OUT_ROOT / "late_window_selections.csv", index=False)
    print(f"\n→ {OUT_ROOT / 'late_window_selections.csv'}")
    print(df[["pet_rp", "n_passes", "criterion", "main_start_h", "start_168h",
              "start_168h_half_lives", "activity_left_pct", "efficiency_main"]]
          .to_string(index=False, float_format=lambda v: f"{v:.3g}"))
    with open(OUT_ROOT / "run_settings.json", "w") as fh:
        json.dump({"geometry": scfg.GEOMETRY, "late_window_max_h": LATE_WINDOW_MAX_H,
                   "alpha_source": scfg.ALPHA_SOURCE, "bed_order": scfg.BED_ORDER}, fh, indent=2)

    for n in n_fig:
        geo = f"SAFOV {scfg.GEOMETRY}"
        lwp.plot_panels(by_n[n], tdt.FIT_PARAMS, "crlb",
                        f"{geo} — CRLB vs delayed-pass start ({n} dynamic passes = "
                        f"{sg.dyn_end_min(n):.0f} min, 15-min delayed pass)",
                        OUT_ROOT / "figures" / f"crlb_168h_N{n}")
        lwp.plot_panels(by_n[n], tdt.FIT_PARAMS, "efficiency",
                        f"{geo} — D/A/L efficiency vs delayed-pass start ({n} dynamic passes)",
                        OUT_ROOT / "figures" / f"efficiency_168h_N{n}")


if __name__ == "__main__":
    main()
