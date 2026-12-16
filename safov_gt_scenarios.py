"""Ground-truth scenarios (uncertain growth, biological change) for the SAFOV results.

Thin wrapper around the shared TDT script ``gt_scenarios.py`` (same ground truth
as the LAFOV study, computed once per validation patient), writing
``dosimetry_scenarios.jsonl`` into every SAFOV protocol folder.

Usage:  python safov_gt_scenarios.py [--check 5] [--workers N]  (default: TDT_N_WORKERS or cores - 2)
"""
from __future__ import annotations

import sys

import safov_config as scfg  # noqa: F401  (puts TDT on sys.path)
import gt_scenarios

if __name__ == "__main__":
    sys.argv += ["--cgn-root", str(scfg.CGN_ROOT)]
    gt_scenarios.main()
