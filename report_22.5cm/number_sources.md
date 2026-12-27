# Number -> source map

All fitted results come from `cgn_results_SAFOV_noprior/` (no population prior,
`fit_config.prior = false`), 420 protocols x 300 validation patients.
`numbers22.json` is produced by `report22.py`, which uses the project's own
`safov_paper_analysis.load()` and `rank()`.

- **Recommended protocol and its MAPE / median RE [IQR]**
  - numbers22.json:selected (cgn_results_SAFOV_noprior/dyn+late/.../p01_6min_soc_D/dosimetry_scenarios.jsonl, scenario=clinical, dt=42)
- **Arm definitions and protocol counts**
  - safov_geometry.py:base_protocols + safov_config.py:N_PASSES_GRID/SOC_PASSES_GRID/SHIFT_STARTS_MIN; count from numbers22.json:n_protocols
- **Selection steps and exclusion counts**
  - numbers22.json:selection_log
- **Arm B (two static passes) vs recommended**
  - numbers22.json:armB_soc_D vs selected
- **Arm C pass-count series**
  - numbers22.json:passes.C (dyn+late, criterion D)
- **Delayed-start window and optimum**
  - safov_config.py late_start_max_h (= tdt_config, 10 half-lives); results_late_window_SAFOV/late_window_selections.csv (main_start_h, start_168h, efficiency_main); numbers22.json:selected.late_h
- **Delayed-pass gain**
  - numbers22.json:late_gain_selected
- **Arm D start-time grid**
  - numbers22.json:armD_grid, selected_armD
- **Bed layout and frame times**
  - safov_config.py (N_BEDS, BED_LENGTH_CM, ORGAN_BED, SOC_START_MIN, DYN/LATE_BED_TIME_S, DYN/LATE_ACQ_TIME_S) via safov_geometry.dynamic_frames/soc_frames/late_frames
- **Interval sweep**
  - numbers22.json:interval_selected (scenario=clinical, dt=0..84)
- **Power curve**
  - numbers22.json:power_selected (bootstrap over clinical dt=42 paired |RE|)
- **With-prior comparison of the recommended protocol**
  - numbers22_prior.json (cgn_results_SAFOV, fit_config.prior = true) vs numbers22.json
- **With-prior selection and delayed-pass gain**
  - numbers22_prior.json:selected, late_gain_selected
