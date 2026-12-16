"""SAFOV inverse problem: CGN on the first N_VALIDATION_SAFOV validation patients.

Protocols (from safov_protocol_optimization.py best_selections.jsonl), every
base protocol of every arm (safov_geometry.base_protocols / protocol_name):
    dyn/       A p05_30min · B soc · C p05_30min_soc · D p03_t60min
    dyn+late/  the same + each criterion's delayed start   folder  p05_30min_A_D
               (criteria with the same start share one folder)

Per patient: the ground truth is simulated exactly as in TDT
(DataGenerator.simulate_data, 1-s grid for 60 min then 1 min), each region is
observed per bed (safov_geometry.build_observations), and CGN uses the TDT
settings (inverse_problem_sweep: clusters, iterations, IRLS loss with α_k²·T_ref,
organ Jacobian mask, prior weight, literature prior of the prior population,
union bounds (tdt_populations.FIT_BOUNDS), per-patient perturbed fit-α — the same perturbation as the LAFOV run).
The fit model is the single-compartment TDT model; each observation is
``Scale · frame_average(TAC)`` (PyCNO ``fit_data[region]["Scale"]``).

Output: cgn_results_SAFOV[_toe_to_head]/<dyn|dyn+late>/<tracer>/<protocol>/
    cgn_patients.jsonl, inverse_summary.csv
Resumable: finished patients are skipped.  Then run safov_dosimetry.py.

Usage:  python safov_inverse_problem.py
"""
from __future__ import annotations

import contextlib
import io
import time
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

import safov_config as scfg
import safov_common as sc
import safov_geometry as sg
import inverse_problem_sweep as ips          # TDT: CGN settings, priors, fit α

tdt = scfg.tdt
FIT_PARAMS = tdt.FIT_PARAMS
IMAGING_MODES = ["dyn", "dyn+late"]
RESUME = True

_CTX: dict = {}


# ── Protocol list ────────────────────────────────────────────────────────────
def protocol_folder(n_passes: int, criteria: list[str] | None = None) -> str:
    """Arm-A folder name (kept for the analysis scripts)."""
    return sg.protocol_name(dict(arm="A", n_passes=n_passes, start_min=0.0, soc=False), criteria)


def build_protocols(best: list[dict]) -> list[dict]:
    """dyn: every base protocol; dyn+late: every base × distinct delayed start."""
    bases: dict[str, dict] = {}
    for r in best:
        b = dict(arm=r.get("arm", "A"), n_passes=int(r["n_passes"]),
                 start_min=float(r.get("dyn_start_min", 0.0)), soc=bool(r.get("soc", False)))
        bases.setdefault(sg.protocol_name(b), b)
    protos: list[dict] = []
    if "dyn" in IMAGING_MODES:
        for name, b in bases.items():
            protos.append({**b, "mode": "dyn", "folder": name, "base": name,
                           "late_start_h": None, "criteria": []})
    if "dyn+late" in IMAGING_MODES:
        for name, b in bases.items():
            by_start: dict[float, list[str]] = {}
            for r in best:
                if r.get("base", protocol_folder(int(r["n_passes"]))) == name:
                    by_start.setdefault(round(float(r["late_start_h"]), 6), []).append(r["criterion"])
            for start_h, crits in sorted(by_start.items()):
                protos.append({**b, "mode": "dyn+late", "folder": sg.protocol_name(b, crits),
                               "base": name, "late_start_h": start_h, "criteria": sorted(crits)})
    return protos


def _fit_config() -> dict:
    return {**ips._fit_config(), "observation_model": "per_bed_scaled",
            "bed_order": scfg.BED_ORDER, "dyn_bed_time_s": scfg.DYN_BED_TIME_S,
            "dyn_acq_time_s": scfg.DYN_ACQ_TIME_S, "late_bed_time_s": scfg.LATE_BED_TIME_S,
            "late_acq_time_s": scfg.LATE_ACQ_TIME_S, "alpha_source": scfg.ALPHA_SOURCE,
            # 22.5 cm: same record as the original run (so its results are resumed)
            **({} if scfg.GEOMETRY == "22.5cm" else
               {"geometry": scfg.GEOMETRY, "bed_length_cm": scfg.BED_LENGTH_CM})}


# ── Worker ───────────────────────────────────────────────────────────────────
def _cgn_job(args: tuple) -> dict:
    proto, p_idx = args
    try:
        return _cgn_job_inner(proto, p_idx)
    except Exception:                                   # keep the pool alive
        return {"error": traceback.format_exc(), "patient_idx": p_idx, "folder": proto["folder"],
                "mode": proto["mode"]}


def _cgn_job_inner(proto: dict, p_idx: int) -> dict:
    od = _CTX["cohort"][p_idx]
    gen = _CTX["generator"]
    noise = _CTX["noise"]
    tracer = _CTX["tracer_name"]
    model_name = _CTX["model_name"]

    late_min = None if proto["late_start_h"] is None else proto["late_start_h"] * 60.0
    frames = sg.protocol_frames(proto["n_passes"], late_min,
                                start_min=proto.get("start_min", 0.0), soc=proto.get("soc", False))
    windows = [(f.start_s, f.end_s, f.dur_s) for f in frames]
    pet_stop, pet_time, pet_bp = ips._pet_sim_params(windows)

    # ground truth (same call as TDT)
    gt_data = gen.simulate_data(model_name, od, tdt.COMPARTMENTS,
                                pet_time=pet_time, pet_breakpoints=pet_bp,
                                spect_stop=ips.GT_SPECT_STOP, spect_steps=ips.GT_SPECT_STEPS)
    fractions = scfg.bed_fractions("validation", p_idx)
    noise_key = ("SAFOV", tdt.MEASUREMENT_NOISE_SEED, tracer, int(p_idx))
    fit_data = sg.build_observations(gt_data["PET_GT"], frames, fractions, noise, noise_key)

    # fit (TDT settings: IRLS least squares, prior, bounds; per-bed Scale)
    model, dose = sc.patient_model(od, model_name, "PET")
    fit_alpha, _ = ips.fit_alpha_for_patient(noise, tracer, p_idx)
    best, fit_meta = ips.fit_patient(model, dose, fit_data, fit_alpha, float(noise["T_ref"]),
                                     _CTX["prior_means"], _CTX["prior_stds"], _CTX["cgn_bounds"])
    gt = sc.flat_unknown(od)
    abs_err = {p: best[p] - float(gt[p]) for p in FIT_PARAMS}
    rel_err = {p: abs_err[p] / float(gt[p]) if gt[p] != 0 else float("nan") for p in FIT_PARAMS}
    kn = od["Known_params"]
    inj = od["Injection_Information"]
    return {
        "patient_idx": int(p_idx),
        "tracer": tracer, "protocol": proto["folder"], "criteria": proto["criteria"],
        "mode": proto["mode"], "pet_rp": _CTX["pet_rp"], "spect_rp": _CTX["spect_rp"],
        "geometry": "SAFOV", "bed_order": scfg.BED_ORDER,
        "arm": proto.get("arm", "A"), "base": proto.get("base", proto["folder"]),
        "n_passes": proto["n_passes"], "dyn_total_min": sg.dyn_end_min(proto["n_passes"]),
        "dyn_start_min": proto.get("start_min", 0.0), "soc": proto.get("soc", False),
        "late_start_h": proto["late_start_h"],
        "late_dur_min": scfg.LATE_SCAN_DUR_MIN if proto["late_start_h"] is not None else None,
        "bed_fractions": {k: [float(x) for x in v] for k, v in fractions.items()},
        "n_observations": {k: int(len(v["Timepoints"])) for k, v in fit_data.items()},
        "patient_info": {
            "bodyHeight": float(kn["Body_Size"]["bodyHeight"]),
            "bodyWeight": float(kn["Body_Size"]["bodyWeight"]),
            "hematocrit": float(kn["hematocrit"]), "GFR": float(kn["GFR"]),
            "phi_PET": (inj.get("phi") or {}).get("PET"),
            "phi_SPECT": (inj.get("phi") or {}).get("SPECT"),
        },
        "noise": {"alpha": noise["alpha"], "T_ref": noise["T_ref"], "noise_key": list(noise_key)},
        "fit_config": _fit_config(),
        "fit_alpha": fit_alpha,
        "fit_meta": fit_meta,
        "gt_params": {p: float(gt[p]) for p in FIT_PARAMS},
        "fitted_params": best,
        "param_errors": {
            "abs_error": abs_err,
            "rel_error_%": {p: float(v * 100) for p, v in rel_err.items()},
            "rmse": float(np.sqrt(np.mean([e ** 2 for e in abs_err.values()]))),
            "mape_%": float(np.mean([abs(v) for v in rel_err.values() if np.isfinite(v)]) * 100),
        },
    }


# ── Driver ───────────────────────────────────────────────────────────────────
def _out_dir(tracer_name: str, proto: dict) -> Path:
    return scfg.CGN_ROOT / proto["mode"] / tracer_name / proto["folder"]


def _completed(path: Path, noise: dict, proto: dict) -> dict[int, dict]:
    """Finished fits of this protocol.  Folder names do not encode the delayed
    start, so a row fitted with a different delayed start is never reused."""
    done = {}
    for r in sc.read_jsonl(path):
        if ("fitted_params" in r and r.get("fit_config") == _fit_config()
                and (r.get("noise") or {}).get("alpha") == noise["alpha"]
                and r.get("late_start_h") == proto["late_start_h"]):
            done[int(r["patient_idx"])] = r
    return done


def _save_summary(out_dir: Path, records: list[dict]) -> None:
    records = sorted(records, key=lambda r: r["patient_idx"])
    sc.write_jsonl(out_dir / "cgn_patients.jsonl", records)
    for stale in ("dosimetry_patients.jsonl", "summary.csv", "dosimetry_long.csv",
                  "summary_by_delta_t.csv", "violin_dosimetry.png"):
        (out_dir / stale).unlink(missing_ok=True)
    rows = []
    for p in FIT_PARAMS:
        rel = np.array([r["param_errors"]["rel_error_%"][p] for r in records], float)
        rel = rel[np.isfinite(rel)]
        rows.append({"type": "param", "name": p, "n": len(rel),
                     "bias_%": float(rel.mean()) if len(rel) else np.nan,
                     "mape_%": float(np.abs(rel).mean()) if len(rel) else np.nan,
                     "rel_error_std_%": float(rel.std(ddof=1)) if len(rel) > 1 else np.nan})
    pd.DataFrame(rows).to_csv(out_dir / "inverse_summary.csv", index=False)


def run_tracer(tracer_name: str, pet_rp: str, spect_rp: str) -> None:
    sel_path = scfg.RESULTS_ROOT / tracer_name / "best_selections.jsonl"
    best = sc.read_jsonl(sel_path)
    if not best:
        raise FileNotFoundError(f"{sel_path} missing — run safov_protocol_optimization.py first")
    gen = sc.make_generator(pet_rp, spect_rp)
    noise = scfg.noise_config(pet_rp)
    # prior: published mean/SD of the prior population; bounds: union ± 10 % (= LAFOV)
    prior_means, prior_stds, cgn_bounds = ips.build_cgn_priors()
    cohort = sc.validation_cohort(gen)
    _CTX.update(cohort=cohort, generator=gen, noise=noise, tracer_name=tracer_name,
                pet_rp=pet_rp, spect_rp=spect_rp, model_name=tdt.locate_sbml(),
                prior_means=prior_means, prior_stds=prior_stds, cgn_bounds=cgn_bounds)

    protos = build_protocols(best)
    print(f"\n=== {tracer_name}: {len(protos)} protocols × {len(cohort)} patients "
          f"(order={scfg.BED_ORDER}) ===")
    for pr in protos:
        late = "" if pr["late_start_h"] is None else f"  + late @ {pr['late_start_h']:.1f} h"
        print(f"  {pr['mode']:9s} {pr['arm']} {pr['folder']:24s}{late}")

    done: dict[str, dict[int, dict]] = {}
    jobs = []
    for pr in protos:
        path = _out_dir(tracer_name, pr) / "cgn_patients.jsonl"
        done[pr["folder"] + pr["mode"]] = _completed(path, noise, pr) if RESUME else {}
        if not RESUME:
            path.unlink(missing_ok=True)
        sc.write_jsonl(path, done[pr["folder"] + pr["mode"]].values())
        jobs += [(pr, i) for i in range(len(cohort)) if i not in done[pr["folder"] + pr["mode"]]]
    print(f"  {len(jobs)} CGN fits to run ({sc.N_WORKERS} workers)")

    by_key = {pr["folder"] + pr["mode"]: pr for pr in protos}
    n_err = 0
    for rec in sc.pmap(_cgn_job, jobs, f"CGN {pet_rp}"):
        if "error" in rec:
            n_err += 1
            print(f"\n[error] {rec['mode']}/{rec['folder']} patient {rec['patient_idx']}:\n{rec['error']}")
            continue
        key = rec["protocol"] + rec["mode"]
        done[key][rec["patient_idx"]] = rec
        sc.append_jsonl(_out_dir(tracer_name, by_key[key]) / "cgn_patients.jsonl", rec)

    for key, pr in by_key.items():
        if done[key]:
            _save_summary(_out_dir(tracer_name, pr), list(done[key].values()))
    print(f"Finished {tracer_name}: {n_err} failed fit(s) → {scfg.CGN_ROOT}")


def main() -> None:
    for tracer_name, pet_rp, spect_rp in scfg.TRACERS:
        run_tracer(tracer_name, pet_rp, spect_rp)


if __name__ == "__main__":
    main()
