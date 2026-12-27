# SNMMI abstract (22.5 cm) - number -> source map

Primary analysis: `cgn_results_SAFOV_noprior/` (no population prior,
`fit_config.prior = false`), 420 protocols x 300 validation patients.
All fitted values via `report_22.5cm/numbers22.json` (built by `report22.py`,
which calls the project's own `safov_paper_analysis.load()` / `rank()`).
Clinical scenario, 42-day PET-therapy interval, unless stated.

| Number in abstract | Source |
|---|---|
| 300-patient design + validation cohorts | `TDT-LAFOV/cohorts/design.jsonl`, `validation.jsonl` (300 lines each) |
| 6 beds, 135 cm | `safov_config.py` N_BEDS=6, BED_LENGTH_CM=22.5 |
| 6-min dynamic pass, 45 s/bed | `safov_config.py` PASS_DURATION_MIN, DYN_ACQ_TIME_S |
| 15-min SoC/delayed pass, 135 s/bed | `safov_config.py` LATE_SCAN_DUR_MIN, LATE_ACQ_TIME_S |
| routine static 60-75 min | `safov_config.py` SOC_START_MIN=60 + LATE_SCAN_DUR_MIN=15 |
| 420 protocols, four arms | `numbers22.json:n_protocols`; arms from `safov_geometry.py:base_protocols` |
| delayed pass up to 11.3 h (10 half-lives) | `tdt_config.late_start_max_h('68Ga')` = 11.285 h; LATE_START_MAX_HALF_LIVES = 10 |
| >=5 MAPE-point margin; organ order | `safov_paper_analysis.py` DELTA=5.0, REGIONS, `rank()` |
| selected protocol = 1 pass (0-6 min) + SoC 60-75 min + delayed 6.25 h | `numbers22.json:selected` (protocol `p01_6min_soc_D`) |
| MAPE 24.4 / 15.9 / 32.8 / 50.7 % | `numbers22.json:selected.clinical42.{Kidney,SG,TumorRest,Tumor1}.mape` |
| kidney median RE -2.2% (IQR -19.2, 20.9) | `numbers22.json:selected.clinical42.Kidney.{median,q1,q3}` |
| all 141 dynamic-only protocols dropped at kidney step | `numbers22.json:selection_log[0]` (region Kidney, dropped_modes.dyn = 141) |
| without delayed pass: 39.0 / 33.5 / 50.1 %, P<1e-13 | `numbers22.json:late_gain_selected.*.mape_a` and `.p` (max P = 6.6e-14) |
| 6 -> 60 min dynamic: kidney <1.5 pts, RTB <=3.9 pts | `numbers22.json:passes.C` (dyn+late, D framing): Kidney 24.00-25.53, RTB 28.86-32.81 |
| two static passes alone: 24.2 / 16.4 / 39.4 / 53.9 % | `numbers22.json:armB_soc_D.clinical42` (protocol `soc_D`) |
| arm B eliminated (not in survivor set) | `rank()` sorts survivors by (mode, dur, Kidney MAPE); `soc_D` has dur = 0 < 6 for `p01_6min_soc_D`, so it would rank first if it had survived - it did not |
| delayed start interior at 6.25 h | `numbers22.json:selected.late_h`; `results_late_window_SAFOV/late_window_selections.csv` (efficiency_main = 1.00, start_168h == main_start_h) |
| power 96% kidneys / 90% RTB at n=50; 18% tumour at n=300 | `numbers22.json:power_selected.curve` |

| protocol 1: routine static alone, 36.1/31.1/53.4/102.3 | `numbers22.json:soc_only_dyn.clinical42` (mode dyn, protocol `soc`) |
| protocol 2: two statics, 24.2/16.4/39.4/53.9 | `numbers22.json:armB_soc_D.clinical42` (arm B, protocol `soc_D`) |
| protocol 3: + one 6-min pass, 24.4/15.9/32.8/50.7 | `numbers22.json:selected.clinical42` (protocol `p01_6min_soc_D`) |
| protocol 4: + ten 6-min passes, 24.3/15.5/30.9/50.9 | `numbers22.json:passes.C["dyn+late|p10_60min_soc_D"].clinical42` |
| best dynamic-only, 32.8/28.4/50.4/80.4 | `numbers22.json:selected_dyn_only.clinical42` (1 pass, 60-66 min) |
| protocol 2 vs 3 paired: K P=0.67, SG P=0.12, RTB +6.6 P=2.9e-07, tumour +3.2 P=4.5e-06 | computed from `cgn_results_SAFOV_noprior/dyn+late/<tracer>/{soc_D,p01_6min_soc_D}/dosimetry_scenarios.jsonl`, field `rel_error_by_scenario_%.clinical["42"]`, 300 paired patients, scipy `wilcoxon` on paired absolute relative error |

## Not in the abstract, available if a reviewer asks
- With a population prior (`cgn_results_SAFOV/`, `numbers22_prior.json`) the rule
  selects `soc_D` (two static passes) and MAPE falls to 19.3 / 13.1 / 24.3 / 26.5 %.
  The no-prior analysis is reported because it does not borrow strength from the
  population the virtual patients were drawn from.
- RedMarrow MAPE is ~0.02-0.07% by construction (plasma parameters are not fitted)
  and is deliberately omitted.
