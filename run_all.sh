#!/usr/bin/env bash
# SAFOV pipeline, TDT-SAFOV-22: 22.5-cm geometry, ⁶⁸Ga only (same code as TDT-SAFOV).
#
# Uses the SAME cohorts, prior, bounds, IRLS fit, fit-α perturbation, dosimetry,
# ground-truth scenarios and selection rule as the LAFOV study: everything that is
# not SAFOV geometry is imported from ../TDT-LAFOV, so the 300 validation patients
# are paired between the two studies.  Only the scanner geometry and the noise
# coefficients differ.
#
# Geometry (SAFOV_GEOMETRY):
#   26cm   (default) 6 × 26 cm, α measured on 26-cm SAFOV reconstructions
#          → results_SAFOV_26cm/, cgn_results_SAFOV_26cm[_noprior]/, paper_analysis_26cm/,
#            TDT-SAFOV-26cm-PAPER/{figures,tables}
#   22.5cm 6 × 22.5 cm, same measured α (the original run, reproducible)
#          → results_SAFOV/, cgn_results_SAFOV[_noprior]/, paper_analysis/, TDT-SAFOV-PAPER/
#
# Expected layout (server):            PyCNO/TDT-LAFOV   PyCNO/TDT-SAFOV
#   (any other folder: export TDT_DIR=/path/to/TDT-LAFOV)
#
# Run inside tmux:
#   bash run_all.sh 2>&1 | tee run_all.log          # everything (default)
#   bash run_all.sh sim      2>&1 | tee run_sim.log  # simulations + fits only
#   bash run_all.sh analysis 2>&1 | tee run_ana.log  # SAFOV-vs-LAFOV analysis only
# Options (environment):
#   TDT_N_WORKERS=N                 workers (default: all cores minus 2)
#   SAFOV_GEOMETRY=26cm             the 26-cm geometry (default here: 22.5cm; 26 cm is run in TDT-SAFOV)
#   SAFOV_TRACERS=68Ga,18F          tracers (default here: 68Ga)
#   SAFOV_BED_ORDER=toe_to_head     sensitivity run (separate output folders)
#   SAFOV_ALPHA_SOURCE=scaled|measured  override the α of the geometry (reference only)
#   SAFOV_ARMS=A,B,C,D              protocol arms simulated and fitted (default: all)
#                                   A from injection · B SoC pass only · C A + SoC pass · D shifted start
#   SAFOV_ANALYSIS_ARMS=A           arms in the existing paper tables (default: A)
# Fits are resumable: rerunning skips finished patients and protocols.
set -euo pipefail
cd "$(dirname "$(readlink -f "$0")")"
STAGE=${1:-all}
case "$STAGE" in all|sim|analysis) ;; *) echo "usage: bash run_all.sh [all|sim|analysis]"; exit 2 ;; esac

export TDT_DIR=${TDT_DIR:-$(readlink -f ../TDT-LAFOV)}
export TDT_N_WORKERS=${TDT_N_WORKERS:-$(( $(nproc) > 3 ? $(nproc) - 2 : 1 ))}
export SAFOV_GEOMETRY=${SAFOV_GEOMETRY:-22.5cm}      # TDT-SAFOV-22
export SAFOV_TRACERS=${SAFOV_TRACERS:-68Ga}         # TDT-SAFOV-22: ⁶⁸Ga only
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
PY=${PYTHON:-python}

step() { echo; echo "=== $* — $(date '+%F %T')"; }

# ── Pre-flight checks ────────────────────────────────────────────────────────
step "checks (stage: $STAGE)"
[ -f "$TDT_DIR/tdt_config.py" ]            || { echo "TDT-LAFOV not found at $TDT_DIR (set TDT_DIR)"; exit 1; }
[ -f "$TDT_DIR/cohorts/design.jsonl" ] && [ -f "$TDT_DIR/cohorts/validation.jsonl" ] \
                                           || { echo "$TDT_DIR/cohorts missing — run TDT-LAFOV/run_all.sh first (shared cohorts)"; exit 1; }
[ -f alpha_calibration_safov.json ]        || { echo "alpha_calibration_safov.json missing"; exit 1; }
"$PY" -c "import pycno.modeling.simulator as s; assert s.SUPPORTS_SCALE, 'pycno without per-point Scale'" \
                                           || { echo "pycno (with Scale support) not importable — activate the pycno env"; exit 1; }
"$PY" - <<'EOF'
import safov_config as s
print(f"TDT-LAFOV : {s.TDT_DIR}")
print(f"cohorts   : {s.COHORT_DIR}  design {s.N_DESIGN}, validation {s.N_VALIDATION_SAFOV}")
print(f"geometry  : {s.GEOMETRY} ({s.N_BEDS} × {s.BED_LENGTH_CM} cm)   bed order: {s.BED_ORDER}   α source: {s.ALPHA_SOURCE}")
print(f"outputs   : {s.RESULTS_ROOT.name}, {s.CGN_ROOT.name}, {s.ANALYSIS_ROOT.name}, {s.PAPER_DIR.name}")
print("RTB % per bed: " + " ".join(f"{100*x:.2f}" for x in s.RTB_MEAN_FRACTION))
print("RoB % per bed: " + " ".join(f"{100*x:.2f}" for x in s.ROB_MEAN_FRACTION) + f"  outside {100*s.ROB_OUTSIDE_FOV:.2f}")
for name, rp, _ in s.TRACERS:
    a = s.noise_config(rp)["alpha"]
    print(f"  α {rp:5s} " + "  ".join(f"{k} {v:.5f}" for k, v in a.items()))
EOF
# output names of this geometry (main run, with the prior)
read -r CGN_DIR ANA_DIR PAPER_DIR < <(TDT_FIT_PRIOR=1 "$PY" -c "import safov_config as s; print(s.CGN_ROOT.name, s.ANALYSIS_ROOT.name, s.PAPER_DIR.name)")
[ -f "$TDT_DIR/cohorts/gt_therapy_177Lu_scenarios.jsonl" ] \
  || echo "note: shared ground truth not found; safov_gt_scenarios.py will compute it once (written to $TDT_DIR/cohorts)"
echo "workers: $TDT_N_WORKERS   tracers: $SAFOV_TRACERS"

# ── 1. Simulations and fits ──────────────────────────────────────────────────
run_sim() {
  # $1 = "" (main run) or "noprior" (ablation: the same fits without the prior)
  step "inverse problem ${1:-}";       "$PY" safov_inverse_problem.py   # → $CGN_DIR[_noprior]/<dyn|dyn+late>/<tracer>/<protocol>/
  step "dosimetry ${1:-}";             "$PY" safov_dosimetry.py         # 177Lu doses, fixed growth 0–84 d
  step "ground-truth scenarios ${1:-}"; "$PY" safov_gt_scenarios.py     # uncertain growth + biological change (shared GT)
}

if [ "$STAGE" != analysis ]; then
  mkdir -p "$PAPER_DIR/figures" "$PAPER_DIR/tables"
  step "cohort dose figure"
  "$PY" "$TDT_DIR/plot_cohort_doses.py" --out "$PAPER_DIR/figures/cohort_doses.pdf"
  step "protocol optimization (design cohort)"
  "$PY" safov_protocol_optimization.py                                   # → results_SAFOV[_26cm]/<tracer>/ (arms A–D)
  step "delayed-pass profiles up to 168 h (supplement)"
  "$PY" safov_late_window_profiles.py                                    # → results_late_window_SAFOV[_26cm]/
  run_sim
  # baselines and power: arm A (N passes from injection) only — the full grid has ~390 protocols
  ARM_A='^p[0-9]{2}_[0-9]+min(_[ADL])*$'
  step "reference predictions";  "$PY" "$TDT_DIR/reference_baselines.py" --cgn-root "$CGN_DIR" --include "$ARM_A"
  step "power analysis";         "$PY" "$TDT_DIR/power_analysis.py" --cgn-root "$CGN_DIR" --out "$ANA_DIR" --include "$ARM_A"
  cp "$ANA_DIR/supp_power.tex" "$PAPER_DIR/tables/"                     # power table of the supplement
  IFS=, read -ra TRS <<< "$SAFOV_TRACERS"
  for t in "${TRS[@]}"; do
    step "results tables $t";    "$PY" safov_results_tables.py --tracer "$t"
  done

  export TDT_FIT_PRIOR=0
  run_sim noprior
  unset TDT_FIT_PRIOR
fi

# ── 2. SAFOV vs LAFOV analysis (needs the LAFOV results of the same patients) ─
if [ "$STAGE" != sim ]; then
  missing=0
  for d in cgn_results_LAFOV cgn_results_LAFOV_noprior; do
    [ -d "$TDT_DIR/$d" ] || { echo "missing $TDT_DIR/$d"; missing=1; }
  done
  if [ $missing = 1 ]; then
    echo "LAFOV results not found — skipped the comparison. Copy them into $TDT_DIR, then: bash run_all.sh analysis"
    [ "$STAGE" = analysis ] && exit 1 || exit 0
  fi
  step "paper analysis";    "$PY" safov_paper_analysis.py       # measurement-error tables / figures
  step "clinical analysis"; "$PY" safov_clinical_analysis.py    # clinical scenario (main results)
  export TDT_FIT_PRIOR=0
  step "paper analysis (no prior)";    "$PY" safov_paper_analysis.py
  step "clinical analysis (no prior)"; "$PY" safov_clinical_analysis.py
  unset TDT_FIT_PRIOR
fi
step "done"
