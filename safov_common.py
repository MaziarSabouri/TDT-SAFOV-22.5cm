"""Shared helpers: cohorts, patient models and parallel map for the SAFOV sweeps.

Model construction mirrors TDT (protocol_optimization_sweep.build_patient_model
and inverse_problem_sweep.run_cgn_for_patient) so the SAFOV simulations are the
same as the LAFOV ones.
"""
from __future__ import annotations

import json
import multiprocessing as mp
import os
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Any, Callable, Iterable

import numpy as np
from tqdm import tqdm

import safov_config as scfg  # noqa: F401  (puts TDT on sys.path)
import pycno
from pycno.fitting.data_generation import DataGenerator, rp_phi_param
from cohort_io import load_cohort

tdt = scfg.tdt
N_WORKERS: int = int(os.environ.get("TDT_N_WORKERS", max(1, (os.cpu_count() or 3) - 2)))


def make_generator(pet_rp: str, spect_rp: str) -> DataGenerator:
    return DataGenerator.from_rp_names(pet_rp=pet_rp, spect_rp=spect_rp)


def design_cohort(generator: DataGenerator) -> list[dict]:
    return load_cohort(scfg.COHORT_DIR, role="design", generator=generator,
                       n_expected=scfg.N_DESIGN)


def validation_cohort(generator: DataGenerator) -> list[dict]:
    """First N_VALIDATION_SAFOV patients of the TDT validation cohort."""
    full = load_cohort(scfg.COHORT_DIR, role="validation", generator=generator,
                       n_expected=scfg.N_VALIDATION_FULL)
    return full[: scfg.N_VALIDATION_SAFOV]


def flat_unknown(od: dict) -> dict[str, float]:
    out: dict[str, float] = {}
    for cat in od["Unknown_params"].values():
        if isinstance(cat, dict):
            out.update(cat)
    return out


def known_params(od: dict, modality: str) -> dict[str, float]:
    """Known model parameters of one patient for PET or SPECT (= TDT)."""
    inj = od["Injection_Information"]
    kn = od["Known_params"]
    params = {
        "lambdaPhys": inj["lambdaPhys"][modality],
        "k_on": inj["k_on"][modality],
        "k_off": inj["k_off"][modality],
        **rp_phi_param(inj, modality),
        "bodyHeight": kn["Body_Size"]["bodyHeight"],
        "bodyWeight": kn["Body_Size"]["bodyWeight"],
        "hematocrit": kn["hematocrit"],
        "GFR": kn["GFR"],
    }
    for k in ("f_SG", "f_Kidney"):
        if k in kn:
            params[k] = kn[k]
    return params


def patient_model(od: dict, model_name: str, modality: str = "PET"):
    """(pycno.Model with known parameters, pycno.Dose) for one patient."""
    inj = od["Injection_Information"]
    mdl = pycno.Model(
        model_name=model_name,
        parameters=known_params(od, modality),
        compartment_volumes=od["Known_params"]["compartment_volumes"],
    )
    dose = pycno.Dose(
        times=[0],
        targets={
            "Blood.Hot": [inj["InjectedActivity"][modality]["Hot"]],
            "Blood.Cold": [inj["InjectedActivity"][modality]["Cold"]],
        },
    )
    return mdl, dose


def fit_param_stats(cohort: list[dict]) -> dict[str, dict[str, float]]:
    """Population mean / sample std of the fitted parameters (= TDT priors)."""
    vals = {p: [flat_unknown(od)[p] for od in cohort] for p in tdt.FIT_PARAMS}
    return {p: {"mean": float(np.mean(v)), "std": float(np.std(v, ddof=1))}
            for p, v in vals.items()}


# ── JSON helpers ─────────────────────────────────────────────────────────────
def json_default(obj: Any):
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, np.floating):
        return float(obj)
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, Path):
        return str(obj)
    raise TypeError(f"Not serialisable: {type(obj)}")


def write_jsonl(path: Path, records: Iterable[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        for rec in records:
            fh.write(json.dumps(rec, default=json_default, ensure_ascii=False) + "\n")


def append_jsonl(path: Path, record: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "a", encoding="utf-8") as fh:
        fh.write(json.dumps(record, default=json_default, ensure_ascii=False) + "\n")
        fh.flush()
        os.fsync(fh.fileno())


def read_jsonl(path: Path) -> list[dict]:
    if not path.exists():
        return []
    out = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if s:
                try:
                    out.append(json.loads(s))
                except json.JSONDecodeError:
                    continue      # truncated last line after a crash
    return out


# ── Parallel map (fork: workers inherit module globals set by the caller) ────
def pmap(fn: Callable, args: list, desc: str, n_workers: int = N_WORKERS):
    """Yield fn(arg) results in completion order with a progress bar."""
    if n_workers <= 1 or len(args) <= 1:
        for a in tqdm(args, desc=desc):
            yield fn(a)
        return
    ctx = mp.get_context("fork")
    with ProcessPoolExecutor(max_workers=min(n_workers, len(args)), mp_context=ctx) as ex:
        futs = [ex.submit(fn, a) for a in args]
        for fut in tqdm(as_completed(futs), total=len(futs), desc=desc):
            yield fut.result()
