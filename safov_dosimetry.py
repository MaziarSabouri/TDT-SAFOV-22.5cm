"""¹⁷⁷Lu dosimetry of the SAFOV CGN fits with TDT's dosimetry_sweep.py, unchanged.

Only its paths are redirected: CGN_ROOT → the SAFOV results, the validation
cohort → the first N_VALIDATION_SAFOV patients (same patient_idx as LAFOV).
Ground-truth doses (with tumour growth, ΔT = 0 … 84 d) are therefore identical
to the LAFOV ones for the same patient.

Usage:  python safov_dosimetry.py
"""
from __future__ import annotations

import multiprocessing as mp

import safov_config as scfg
import safov_common as sc
import dosimetry_sweep as ds                 # TDT


def main() -> None:
    mp.set_start_method("fork", force=True)   # workers inherit the patched globals
    ds.CGN_ROOT = scfg.CGN_ROOT
    ds.COHORT_DIR = scfg.COHORT_DIR
    ds.N_VALIDATION = scfg.N_VALIDATION_FULL
    ds._here = scfg.HERE                      # tumor_growth_settings.csv goes here, not into TDT/
    ds._load_validation_cohort = sc.validation_cohort
    ds.main()


if __name__ == "__main__":
    main()
