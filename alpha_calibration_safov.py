#!/usr/bin/env python3
"""PET noise coefficient alpha for the SAFOV geometry.

Same patients, frames, ROIs, and estimator as the LAFOV calibration
(``TDT-LAFOV/alpha_calibration.py``, imported unchanged), but the dynamic
frames are the SAFOV reconstructions of the same acquisitions:

    frames : <ALPHA_ROOT>/Patients-SAFOV/<P>/SFOV      (30 x 10 s, as for LAFOV)
    masks  : <ALPHA_ROOT>/Patients/<P>/Masks           (the LAFOV RTSTRUCTs)
    patients: P1 and P3 (P2 excluded, as for LAFOV)

The SAFOV frames are on the same image grid and frame of reference as the
LAFOV frames (checked at run time), so the LAFOV masks apply directly.

Outputs (TDT-SAFOV/):
    alpha_calibration_safov.json
    alpha_calibration_safov/alpha_per_roi.csv, fits_P*.png, tacs_as_stored.png,
                            roi_stats_P*.npz (cached ROI sums)
    alpha_calibration_safov/lafov_vs_safov.csv  (alpha ratio SAFOV / LAFOV per ROI)

Usage:
    python alpha_calibration_safov.py           # uses cached ROI sums if present
    python alpha_calibration_safov.py --force   # re-read all DICOM frames
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
LAFOV_DIR = HERE.parent / "TDT-LAFOV"
sys.path.insert(0, str(LAFOV_DIR))
import alpha_calibration as ac  # noqa: E402  (LAFOV method, unchanged)

ALPHA_ROOT = Path("/home/msabouri/Projects/03-Curve-Fitting/PYCNO/Private-PyCNO/testing/"
                  "Maziar/Other/Alpha estimation")
SAFOV_FRAMES = ALPHA_ROOT / "Patients-SAFOV"
LAFOV_PATIENTS = ALPHA_ROOT / "Patients"
PATIENTS = ["P1", "P3"]                      # same two patients as the LAFOV calibration
OUT_DIR = HERE / "alpha_calibration_safov"
OUT_JSON = HERE / "alpha_calibration_safov.json"
LAFOV_JSON = LAFOV_DIR / "alpha_calibration.json"
STAGE = OUT_DIR / "_inputs"                  # <P>/Recons -> SAFOV frames, <P>/Masks -> LAFOV masks


def stage_inputs() -> Path:
    """Symlink SAFOV frames and LAFOV masks into the layout ac.run_patient expects."""
    for p in PATIENTS:
        d = STAGE / p
        d.mkdir(parents=True, exist_ok=True)
        for name, target in (("Recons", SAFOV_FRAMES / p / "SFOV"), ("Masks", LAFOV_PATIENTS / p / "Masks")):
            if not target.is_dir():
                raise FileNotFoundError(target)
            link = d / name
            if link.is_symlink() or link.exists():
                if link.resolve() != target.resolve():
                    raise RuntimeError(f"{link} points elsewhere")
            else:
                link.symlink_to(target, target_is_directory=True)
    return STAGE


def check_same_grid() -> None:
    """SAFOV frames must share grid and frame of reference with the LAFOV frames."""
    for p in PATIENTS:
        _, g_s, _ = ac.discover_frames(SAFOV_FRAMES / p / "SFOV")
        _, g_l, _ = ac.discover_frames(LAFOV_PATIENTS / p / "Recons")
        same = (g_s.shape == g_l.shape and np.allclose(g_s.slice_pos, g_l.slice_pos, atol=1e-3)
                and np.allclose(g_s.ipp0, g_l.ipp0, atol=1e-3)
                and np.isclose(g_s.ps_row, g_l.ps_row) and np.isclose(g_s.ps_col, g_l.ps_col)
                and g_s.frame_of_reference == g_l.frame_of_reference)
        if not same:
            raise ValueError(f"{p}: SAFOV grid differs from LAFOV; masks cannot be reused directly")
        print(f"{p}: SAFOV grid = LAFOV grid {g_s.shape}, same frame of reference")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args(argv)

    check_same_grid()
    root = stage_inputs()
    results = [ac.run_patient(root / p, OUT_DIR, args.force, args.workers) for p in PATIENTS]
    ac.plot_tacs_as_stored(results, OUT_DIR)
    for d in results:
        d.pop("_tacs_dc", None)
    out = ac.build_output(results)
    out["source"]["geometry"] = "SAFOV reconstruction of the LAFOV acquisitions"
    out["source"]["frames"] = str(SAFOV_FRAMES)
    out["source"]["masks"] = str(LAFOV_PATIENTS) + "/<P>/Masks (LAFOV)"

    rows = [r for d in results for r in d["rois"]]
    with open(OUT_DIR / "alpha_per_roi.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=[k for k in rows[0] if k != "alpha_ci95"]
                           + ["alpha_ci95_lo", "alpha_ci95_hi"])
        w.writeheader()
        for r in rows:
            rr = {k: v for k, v in r.items() if k != "alpha_ci95"}
            rr["alpha_ci95_lo"], rr["alpha_ci95_hi"] = r["alpha_ci95"]
            w.writerow(rr)

    # comparison with the LAFOV calibration (same patients, same ROIs)
    laf = json.loads(LAFOV_JSON.read_text())
    laf_rows = {(r["patient"], r["roi"]): r for d in laf["patients"] for r in d["rois"]}
    comp = []
    for r in rows:
        l = laf_rows.get((r["patient"], r["roi"]))
        if l:
            comp.append({"patient": r["patient"], "roi": r["roi"], "alpha_lafov": l["alpha"],
                         "alpha_safov": r["alpha"], "ratio_safov_lafov": r["alpha"] / l["alpha"],
                         "A_mean_lafov_MBq": l["A_mean_MBq"], "A_mean_safov_MBq": r["A_mean_MBq"]})
    with open(OUT_DIR / "lafov_vs_safov.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(comp[0]))
        w.writeheader()
        w.writerows(comp)
    out["ratio_to_lafov"] = {g: out["aggregated"][g]["alpha"] / laf["aggregated"][g]["alpha"]
                             for g in out["aggregated"] if g in laf["aggregated"]}
    OUT_JSON.write_text(json.dumps(out, indent=2, default=ac._json_default) + "\n")

    print("\nAggregated SAFOV alpha (18F) and ratio to LAFOV:")
    for k, v in out["aggregated"].items():
        print(f"  {k:10s} alpha = {v['alpha']:.5f}  SD {v['sd']:.5f}  CV {v['cv_%']:.0f} %  "
              f"ratio SAFOV/LAFOV = {out['ratio_to_lafov'].get(k, float('nan')):.2f}")
    print("\nalpha by PET radionuclide (SAFOV):")
    for rp, d in out["alpha_by_rp"].items():
        print(f"  {rp:5s} " + "  ".join(f"{c}={a:.5f}" for c, a in d.items()))
    print(f"\nWrote {OUT_JSON}\n      {OUT_DIR}/alpha_per_roi.csv, lafov_vs_safov.csv, fits_*.png")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
