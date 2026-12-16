"""SAFOV protocol optimisation (design cohort, population Fisher information).

Base protocols (safov_geometry.base_protocols) — NOT optimised, every one is
fitted by the inverse problem:
    A  N = 1 … 10 passes from injection (6 … 60 min)
    B  the standard-of-care (SoC) whole-body pass at 60 min only
    C  N passes from injection + the SoC pass (passes end ≤ 60 min)
    D  N = 1 … 10 passes starting at t0 = 5, 10, …, 60 min
With fixed 45-s bed frames a dynamic part is fully defined by (N, t0); the
dynamic-only D, A and L are only reported (descriptive, no selection).
Stage B (the only optimisation) — one whole-body delayed pass (6 beds × 2.5 min
= 15 min) added to every base protocol.  For every base and criterion its start
is placed where the criterion is best (argmax D, argmin A / L), from the end of
the base protocol + 30 min to min(10 T½, 168 h), every 0.5 h — the same rule as TDT.

The Fisher information uses the per-bed observation model of safov_geometry
(fraction w of a region in each bed, noise of the observed part), the measured SAFOV α,
relative (log-parameter) units and the TDT L-optimality dose weights
(∂ln TIA/∂ln θ of the ¹⁷⁷Lu therapy for kidney, SG and primary tumour).
Per patient the FIM of every distinct bed frame is computed once (dynamic and
SoC frames on a 1-s grid, delayed passes for every whole-minute start on a
0.5-min grid); a protocol's FIM is the sum of its frames.

Output: results_SAFOV[_26cm][_toe_to_head]/<tracer>/
    best_selections.jsonl            one row per (base protocol, criterion)
    dynamic_information.csv          D, A, L of every base protocol (descriptive)
    stage_b_scores.csv               score per (base protocol, criterion, start)
    pet_population_fit_params_stats.jsonl, sensitivity_weights.jsonl
    figures/dynamic_information.png, figures/shifted_information.png,
    figures/stage_b_<crit>.png

Usage:  python safov_protocol_optimization.py
"""
from __future__ import annotations

import json
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import safov_config as scfg
import safov_common as sc
import safov_geometry as sg
from pycno.fitting.protocol_optimization import (
    OPTIMALITY_CRITERIA, compute_optimality_criteria, compute_population_fim_scores,
    criterion_score,
)
from protocol_optimization_sweep import compute_jacobian_dense   # TDT (same Jacobian)

tdt = scfg.tdt
PK_CRITERIA = ["D", "A", "L"]
DOSE_REGIONS = ["Kidney", "SG", "Tumor1"]          # = TDT L-optimality regions
SENS_STOP_MIN = 720 * 60                            # = TDT
DYN_STEP_S = 1.0                                    # 1-s grid for the dynamic part
LATE_STEP_MIN = 0.5                                 # 0.5-min grid for the delayed part

# Worker context (set in main before the fork)
_CTX: dict = {}


# ── Workers ──────────────────────────────────────────────────────────────────
def _sens_worker(p_idx: int) -> np.ndarray:
    """g[k, j] = ∂ln TIA_k/∂ln θ_j of the ¹⁷⁷Lu therapy (= TDT _sens_worker)."""
    od = _CTX["cohort"][p_idx]
    mdl, dose = sc.patient_model(od, _CTX["model_name"], "SPECT")
    t, tacs, J = compute_jacobian_dense(mdl, od, dose, SENS_STOP_MIN, SENS_STOP_MIN + 1)
    idx = [tdt.COMPARTMENTS.index(r) for r in DOSE_REGIONS]
    tia = np.trapezoid(tacs[:, idx], t, axis=0)
    dtia = np.trapezoid(J[idx], t, axis=1)
    return dtia / tia[:, None]


def _fim_worker(p_idx: int):
    """Per-patient FIM of every base protocol and of the delayed pass at every start.

    Returns (p_idx, fim_base (n_base, p, p), fim_late (n_late_starts, p, p)) with
    the late starts of _CTX["late_starts_min"].
    """
    od = _CTX["cohort"][p_idx]
    noise = _CTX["noise"]
    fr = scfg.bed_fractions("design", p_idx)
    mdl, dose = sc.patient_model(od, _CTX["model_name"], "PET")
    bases = _CTX["bases"]

    # dynamic + SoC frames: every distinct frame once (1-s grid)
    frame_sets = [sg.protocol_frames(b["n_passes"], None, start_min=b["start_min"], soc=b["soc"])
                  for b in bases]
    uniq: dict = {}
    for fs in frame_sets:
        for f in fs:
            uniq.setdefault(f, len(uniq))
    frames = list(uniq)
    stop = max(f.end_s for f in frames) / 60.0 + 1.0
    t_d, tacs_d, J_d = compute_jacobian_dense(mdl, od, dose, stop,
                                              int(round(stop * 60 / DYN_STEP_S)) + 1)
    f_fim = sg.frame_fims(t_d, tacs_d, J_d, frames, fr, noise)
    fim_base = np.stack([f_fim[[uniq[f] for f in fs]].sum(axis=0) for fs in frame_sets])

    # delayed pass at every needed whole-minute start (0.5-min grid)
    starts = _CTX["late_starts_min"]
    late_stop = float(starts.max()) + scfg.LATE_SCAN_DUR_MIN + 1.0
    t_l, tacs_l, J_l = compute_jacobian_dense(
        mdl, od, dose, late_stop, int(round(late_stop / LATE_STEP_MIN)) + 1)
    fim_late = np.zeros((len(starts), *fim_base.shape[1:]))
    for k0 in range(0, len(starts), 2000):                 # chunks: bounded memory
        chunk = starts[k0:k0 + 2000]
        lf = [f for s in chunk for f in sg.late_frames(s)]
        ff = sg.frame_fims(t_l, tacs_l, J_l, lf, fr, noise)
        fim_late[k0:k0 + len(chunk)] = ff.reshape(len(chunk), scfg.N_BEDS, *ff.shape[1:]).sum(axis=1)
    return p_idx, fim_base, fim_late


def late_starts_needed(bases: list[dict], late_max_h: float) -> np.ndarray:
    """Union of the delayed-pass candidate starts of all base protocols [min]."""
    return np.unique(np.concatenate([sg.late_start_grid_from(b["base_end_min"], late_max_h)
                                     for b in bases]))


# ── Main ─────────────────────────────────────────────────────────────────────
def _l_weight_matrix(grads: np.ndarray) -> np.ndarray:
    """W with WᵀW = mean_i Σ_k g_ik g_ikᵀ (= TDT run_sensitivity_analysis)."""
    M = np.einsum("ikj,ikl->jl", grads, grads) / grads.shape[0]
    M = 0.5 * (M + M.T)
    lam, V = np.linalg.eigh(M)
    return np.sqrt(np.clip(lam, 0.0, None))[:, None] * V.T


def _best_start(scores: np.ndarray, cid: str) -> int:
    if OPTIMALITY_CRITERIA[cid].sense == "max":
        return int(np.argmax(np.where(np.isfinite(scores), scores, -np.inf)))
    return int(np.argmin(np.where(np.isfinite(scores), scores, np.inf)))


def run_tracer(tracer_name: str, pet_rp: str, spect_rp: str) -> None:
    t0 = time.time()
    out_dir = scfg.RESULTS_ROOT / tracer_name
    (out_dir / "figures").mkdir(parents=True, exist_ok=True)
    gen = sc.make_generator(pet_rp, spect_rp)
    cohort = sc.design_cohort(gen)
    noise = scfg.noise_config(pet_rp)
    late_max_h = scfg.late_start_max_h(pet_rp)
    bases = sg.base_protocols()
    _CTX.update(cohort=cohort, model_name=tdt.locate_sbml(), noise=noise,
                late_max_h=late_max_h, bases=bases,
                late_starts_min=late_starts_needed(bases, late_max_h))
    print(f"\n=== {tracer_name}  ({len(cohort)} design patients, order={scfg.BED_ORDER}, "
          f"{len(bases)} base protocols (arms {','.join(scfg.ARMS)}), "
          f"late starts up to {late_max_h:.2f} h) ===")

    stats = sc.fit_param_stats(cohort)
    sc.write_jsonl(out_dir / "pet_population_fit_params_stats.jsonl",
                   [{"tracer": tracer_name, "pet_rp": pet_rp, "parameter": p, **v}
                    for p, v in stats.items()])

    # L-optimality weights
    grads = np.zeros((len(cohort), len(DOSE_REGIONS), len(tdt.FIT_PARAMS)))
    for i, g in sc.pmap(_sens_idx_worker, list(range(len(cohort))), "¹⁷⁷Lu dose gradients"):
        grads[i] = g
    W_L = _l_weight_matrix(grads)
    mean_g, rms_g = grads.mean(axis=0), np.sqrt((grads ** 2).mean(axis=0))
    sc.write_jsonl(out_dir / "sensitivity_weights.jsonl", [
        {"tracer": tracer_name, "spect_rp": spect_rp, "parameter": p, "region": r,
         "mean_dlnTIA_dlntheta": float(mean_g[k, j]), "rms_dlnTIA_dlntheta": float(rms_g[k, j])}
        for j, p in enumerate(tdt.FIT_PARAMS) for k, r in enumerate(DOSE_REGIONS)])

    # Per-patient Fisher information
    bases = _CTX["bases"]
    late_starts = _CTX["late_starts_min"]
    p = len(tdt.FIT_PARAMS)
    fim_base = np.zeros((len(cohort), len(bases), p, p))
    fim_late_sum = np.zeros((len(late_starts), p, p))
    for p_idx, f_base, f_late in sc.pmap(_fim_worker, list(range(len(cohort))), "FIM (base + late)"):
        fim_base[p_idx] = f_base
        fim_late_sum += f_late
    fim_late_pop = fim_late_sum / len(cohort)

    # Base protocols: descriptive information only (no selection)
    scores_a = compute_population_fim_scores(fim_base, PK_CRITERIA, c_matrix=W_L)
    df_a = pd.DataFrame({**{k: [b[k] for b in bases] for k in ("arm", "folder", "n_passes",
                                                                 "start_min", "soc", "base_end_min")},
                         "dyn_total_min": [sg.dyn_end_min(b["n_passes"]) for b in bases],
                         **{cid: scores_a[cid] for cid in PK_CRITERIA}})
    df_a.to_csv(out_dir / "dynamic_information.csv", index=False)

    # Stage B
    fim_base_pop = fim_base.mean(axis=0)
    rows_b, best = [], []
    for k, b in enumerate(bases):
        starts = sg.late_start_grid_from(b["base_end_min"], late_max_h)
        idx = np.searchsorted(late_starts, starts)
        crits = [compute_optimality_criteria(fim_base_pop[k] + fim_late_pop[i], c_matrix=W_L)
                 for i in idx]
        for cid in PK_CRITERIA:
            sc_b = np.array([criterion_score(c, cid) for c in crits])
            s_idx = _best_start(sc_b, cid)
            rows_b += [{"arm": b["arm"], "base": b["folder"], "n_passes": b["n_passes"],
                        "start_min": b["start_min"], "soc": b["soc"], "criterion": cid,
                        "start_h": st / 60.0, "score": v} for st, v in zip(starts, sc_b)]
            best.append({
                "tracer": tracer_name, "pet_rp": pet_rp, "spect_rp": spect_rp,
                "geometry": "SAFOV", "bed_order": scfg.BED_ORDER,
                "arm": b["arm"], "base": b["folder"], "n_passes": b["n_passes"],
                "dyn_start_min": b["start_min"], "soc": b["soc"],
                "dyn_total_min": sg.dyn_end_min(b["n_passes"]),      # dynamic table time (burden)
                "base_end_min": b["base_end_min"], "criterion": cid,
                "dynamic_score": float(scores_a[cid][k]),
                "late_start_h": float(starts[s_idx] / 60.0),
                "late_dur_min": scfg.LATE_SCAN_DUR_MIN,
                "late_bed_time_s": scfg.LATE_BED_TIME_S,
                "stage_b_score": float(sc_b[s_idx]),
            })
    pd.DataFrame(rows_b).to_csv(out_dir / "stage_b_scores.csv", index=False)
    sc.write_jsonl(out_dir / "best_selections.jsonl", best)
    with open(out_dir / "run_settings.json", "w") as fh:
        json.dump({"bed_order": scfg.BED_ORDER, "n_design": len(cohort),
                   "noise": noise, "late_max_h": late_max_h, "arms": scfg.ARMS,
                   "shift_starts_min": scfg.SHIFT_STARTS_MIN, "soc_start_min": scfg.SOC_START_MIN,
                   "dyn_bed_time_s": scfg.DYN_BED_TIME_S, "dyn_acq_time_s": scfg.DYN_ACQ_TIME_S,
                   "late_bed_time_s": scfg.LATE_BED_TIME_S, "late_acq_time_s": scfg.LATE_ACQ_TIME_S,
                   "alpha_source": scfg.ALPHA_SOURCE,
                   "geometry": scfg.GEOMETRY, "bed_length_cm": scfg.BED_LENGTH_CM,
                   "organ_bed": scfg.ORGAN_BED, "rtb_mean_fraction": scfg.RTB_MEAN_FRACTION,
                   "rtb_dirichlet_conc": scfg.RTB_DIRICHLET_CONC,
                   "rob_mean_fraction": scfg.ROB_MEAN_FRACTION,
                   "rob_outside_fov": scfg.ROB_OUTSIDE_FOV}, fh, indent=2, default=sc.json_default)

    _plot_dynamic_information(out_dir, df_a, tracer_name)
    _plot_stage_b(out_dir, pd.DataFrame(rows_b), best, tracer_name)
    print(f"Done in {(time.time() - t0) / 60:.1f} min → {out_dir}")


def _sens_idx_worker(p_idx: int):
    return p_idx, _sens_worker(p_idx)


def _plot_dynamic_information(out_dir, df_a, tracer_name) -> None:
    """D, A, L without the delayed pass (descriptive only): arm A vs passes,
    arm D as a passes × start heat map, arms B and C as reference lines."""
    a = df_a[df_a["arm"] == "A"]
    fig, axes = plt.subplots(1, 3, figsize=(13, 3.6), layout="constrained")
    for ax, cid in zip(axes, PK_CRITERIA):
        ax.plot(a["dyn_total_min"], a[cid], "o-", color="0.25", label="A: from injection")
        c = df_a[df_a["arm"] == "C"]
        if len(c):
            ax.plot(c["dyn_total_min"], c[cid], "s--", color="tab:orange", label="C: + SoC pass")
        bb = df_a[df_a["arm"] == "B"]
        if len(bb):
            ax.axhline(float(bb[cid].iloc[0]), color="tab:red", ls=":", label="B: SoC pass only")
        ax.set_xlabel("Dynamic duration (min) = 6 × passes")
        ax.set_title(f"{OPTIMALITY_CRITERIA[cid].label}")
        ax.set_xticks(a["dyn_total_min"])
        if OPTIMALITY_CRITERIA[cid].sense == "min":
            ax.set_yscale("log")
        ax.grid(alpha=0.3)
    axes[0].legend(fontsize=7)
    fig.suptitle(f"{tracer_name} — SAFOV, population information without the delayed pass (no selection)")
    fig.savefig(out_dir / "figures" / "dynamic_information.png", dpi=150)
    plt.close(fig)

    d = df_a[df_a["arm"].isin(["A", "D"])]
    if d["start_min"].nunique() > 1:
        fig, axes = plt.subplots(1, 3, figsize=(14, 4), layout="constrained")
        for ax, cid in zip(axes, PK_CRITERIA):
            g = d.pivot(index="start_min", columns="n_passes", values=cid)
            v = np.log10(g.values) if OPTIMALITY_CRITERIA[cid].sense == "min" else g.values
            im = ax.imshow(v, origin="lower", aspect="auto", cmap="viridis_r"
                           if OPTIMALITY_CRITERIA[cid].sense == "min" else "viridis",
                           extent=[g.columns.min() - .5, g.columns.max() + .5,
                                   g.index.min() - 2.5, g.index.max() + 2.5])
            fig.colorbar(im, ax=ax, label=("log10 " if OPTIMALITY_CRITERIA[cid].sense == "min" else "")
                         + OPTIMALITY_CRITERIA[cid].label)
            ax.set_xlabel("Passes (6 min each)")
            ax.set_ylabel("First pass starts (min p.i.)")
            ax.set_title(f"{OPTIMALITY_CRITERIA[cid].label} (better: "
                         f"{'low' if OPTIMALITY_CRITERIA[cid].sense == 'min' else 'high'})")
        fig.suptitle(f"{tracer_name} — arms A (t0 = 0) and D (shifted), without the delayed pass")
        fig.savefig(out_dir / "figures" / "shifted_information.png", dpi=150)
        plt.close(fig)


def _plot_stage_b(out_dir, df_b, best, tracer_name) -> None:
    """Stage-B score vs delayed start for arm A (one line per number of passes)."""
    cmap = plt.get_cmap("viridis")
    df_b = df_b[df_b["arm"] == "A"]
    for cid in PK_CRITERIA:
        fig, ax = plt.subplots(figsize=(7, 4), layout="constrained")
        sub = df_b[df_b["criterion"] == cid]
        for n in scfg.N_PASSES_GRID:
            s = sub[sub["n_passes"] == n]
            if s.empty:
                continue
            ax.plot(s["start_h"], s["score"], color=cmap((n - 1) / 9), lw=1.2, label=f"{n}")
            b = next(r for r in best if r["arm"] == "A" and r["criterion"] == cid and r["n_passes"] == n)
            ax.plot(b["late_start_h"], b["stage_b_score"], "o", color=cmap((n - 1) / 9))
        if OPTIMALITY_CRITERIA[cid].sense == "min":
            ax.set_yscale("log")
        ax.set_xlabel("Delayed whole-body scan start (h p.i.)")
        ax.set_ylabel(OPTIMALITY_CRITERIA[cid].label)
        ax.legend(title="passes", fontsize=7, ncol=2)
        ax.grid(alpha=0.3)
        ax.set_title(f"{tracer_name} — Stage B ({cid}), arm A")
        fig.savefig(out_dir / "figures" / f"stage_b_{cid}.png", dpi=150)
        plt.close(fig)


def main() -> None:
    for tracer_name, pet_rp, spect_rp in scfg.TRACERS:
        run_tracer(tracer_name, pet_rp, spect_rp)


if __name__ == "__main__":
    main()
