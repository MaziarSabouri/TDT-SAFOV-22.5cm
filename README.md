# TDT-SAFOV — PET protocol optimization for short-axial-FOV PET

This is the same virtual trial as `../TDT-LAFOV` (LAFOV), run on a short-axial-FOV scanner with step-and-shoot whole-body passes.

There are two geometries, chosen with `SAFOV_GEOMETRY`:

| | `26cm` (default) | `22.5cm` (original run) |
|---|---|---|
| Beds | 6 × 26 cm = 156 cm (vertex to mid-shank) | 6 × 22.5 cm = 135 cm (vertex to below the knee) |
| α | measured on 26-cm SAFOV reconstructions | the same measured α (as used in the original run) |
| RTB / RoB bed fractions | computed from anatomical landmarks (`safov_bed_layout.py`) | the original values (unchanged, so the run is reproducible) |
| Outputs | `results_SAFOV_26cm/`, `cgn_results_SAFOV_26cm[_noprior]/`, `paper_analysis_26cm/`, `TDT-SAFOV-26cm-PAPER/` | `results_SAFOV/`, `cgn_results_SAFOV[_noprior]/`, `paper_analysis/`, `TDT-SAFOV-PAPER/` |

Everything that is not specific to the geometry is imported from `../TDT-LAFOV`:
- the PBPK model and the fitted parameters;
- the cohorts (300 design + 300 validation);
- the Gaussian prior (the published prior population) and the bounds (union of both populations, ±10%);
- the IRLS least-squares fit and the per-patient fit-α perturbation;
- the ¹⁷⁷Lu dosimetry, tumour growth, the ground-truth scenarios and the selection rule.

Because of this, every validation patient is paired with the same patient in the LAFOV run. Only two things differ: the scanner geometry and the noise coefficients.

## Design

| Item | Setting | Where (`safov_config.py`) |
|---|---|---|
| Beds | 6 beds, no overlap (26 or 22.5 cm each), step-and-shoot | `GEOMETRY`, `BED_LENGTH_CM` |
| Dynamic | Multi-pass from injection. 1-min slot per bed (45 s acquisition + 15 s move), 6 min per pass, N = 1…10 passes | `DYN_*`, `N_PASSES_GRID` |
| Bed order | Head → toe on every pass (toe → head: `SAFOV_BED_ORDER=toe_to_head`) | `BED_ORDER` |
| Delayed scan | One whole-body pass, 2.5 min per bed = 15 min (as LAFOV). Start placed by D/A/L, from the last pass + 30 min up to min(5 T½, 168 h), in 0.5-h steps | `LATE_*` |
| Organs | SG in B1, kidneys in B3, primary tumour in B4 (whole organ in one bed; both geometries) | `ORGAN_BED` |
| RTB | Per-patient Dirichlet fractions, following skeletal tumour volume. 26 cm: 5.7 / 40.3 / 34.5 / 16.9 / 2.6 / 0 % (no RTB in B6, the shanks) | `RTB_*` |
| Rest + blood | Per-patient fractions (segmental body mass). 26 cm: 5.7 / 24.4 / 24.7 / 19.6 / 15.3 / 5.2 %, 5.2 % outside; 22.5 cm: 9.2 % outside | `ROB_*` |
| Patients | Design 300 (delayed-pass placement), validation 300: the LAFOV cohorts | `N_DESIGN`, `N_VALIDATION_SAFOV` |
| Tracers | ¹⁸F, ⁶⁸Ga, ⁴⁴Sc, ⁶⁴Cu, ⁸⁹Zr + ¹⁷⁷Lu-PSMA-617 | `TRACERS` |

**Observation model.** In a frame of bed b, region k is observed as
`y = w_kb · Ā_k(frame) + ε`, with `Var ε = α_k² · w_kb Ā_k · T_ref / Δt`.
- The fit uses the single-compartment TDT model with known w, through PyCNO's `fit_data[region]["Scale"]`.
- Each bed sample keeps its own acquisition time.

**Noise coefficients α_k (26-cm geometry)** are measured, not scaled:
- Source: the same two calibration patients as LAFOV (P1, P3), with the list-mode data reconstructed as a 26-cm SAFOV.
- Everything else is as in LAFOV: the same 30 × 10-s frames, the same LAFOV masks, and the same estimator and aggregation.
- Script: `alpha_calibration_safov.py`. Output: `alpha_calibration_safov.json`.

| Region (¹⁸F) | SAFOV α | LAFOV α | Ratio |
|---|---|---|---|
| SG | 0.00668 | 0.00559 | 1.20 |
| Kidney | 0.01519 | 0.01405 | 1.08 |
| Rest + blood | 0.02492 | 0.02590 | 0.96 |
| Tumour | 0.01021 | 0.00728 | 1.40 |

Other tracers are scaled by √(PF_18F / PF_X), as for LAFOV.

The 22.5-cm geometry uses the same measured α, as its original run did; no 22.5-cm reconstructions exist. If sensitivity is proportional to axial length, a 22.5-cm scanner would have about √(26/22.5) = 1.075 × higher α for count-limited regions. The sensitivity-scaled α (α_LAFOV × √(83.0/37.9) = 1.48) remains available as a reference: `SAFOV_ALPHA_SOURCE=scaled`.

Noise is drawn per (patient, region, bed frame). As a result:
- the N-pass data are the first N passes of the 10-pass data;
- the dynamic part is shared with the dyn + late protocols, so comparisons across protocols are paired.

## Run on the server

Layout: `PyCNO/TDT-LAFOV` and `PyCNO/TDT-SAFOV`. If TDT-LAFOV is elsewhere, `export TDT_DIR=/path/to/TDT-LAFOV`.

Requirements:
- the `pycno` environment (PyCNO with per-point `Scale` support, `TDT-LAFOV/requirements-server.txt`);
- `TDT-LAFOV/cohorts/`;
- for the comparison step, the LAFOV results `TDT-LAFOV/cgn_results_LAFOV{,_noprior}/`.

```bash
cd PyCNO/TDT-SAFOV && git pull
tmux new -s safov
conda activate pycno
bash run_all.sh 2>&1 | tee run_all.log        # 26 cm, all stages;  "sim" or "analysis" for one stage
# SAFOV_GEOMETRY=22.5cm bash run_all.sh ...    # the original 22.5-cm run
# detach: Ctrl-b d      re-attach: tmux attach -t safov
```

`run_all.sh` runs these steps in order:
1. Checks (paths, cohorts, pycno; prints the geometry, bed fractions, α and output folders).
2. Cohort dose figure.
3. Protocol optimization (design cohort).
4. IRLS fits (300 validation patients × all protocols × 5 tracers).
5. Doses.
6. Ground-truth scenarios.
7. Reference predictions.
8. Power analysis.
9. Results tables.
10. No-prior ablation (`TDT_FIT_PRIOR=0`).
11. SAFOV-vs-LAFOV paper and clinical analysis, with and without the prior.

It stops at the first error. The fits are resumable: rerunning skips finished patients and protocols.

Bring back (26 cm):
- `run_all.log`
- `results_SAFOV_26cm/`
- `cgn_results_SAFOV_26cm/`
- `cgn_results_SAFOV_26cm_noprior/`
- `paper_analysis_26cm/`
- `paper_analysis_26cm_noprior/`
- `TDT-SAFOV-26cm-PAPER/figures/`
- `TDT-SAFOV-26cm-PAPER/tables/`

Patient sampling figure: `python plot_patient_sampling.py --patient 0 --passes 10 --late-h 2`.
