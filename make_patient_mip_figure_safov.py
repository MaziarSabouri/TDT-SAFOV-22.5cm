"""Coronal MIPs of the SAFOV noise-calibration patients (P1, P3) with their ROIs.

Same figure as TDT-LAFOV/make_patient_mip_figure.py, but from the SAFOV
reconstructions (mean of the 30 dynamic frames, physical activity) with the
LAFOV masks, staged by alpha_calibration_safov.py.

Output: TDT-SAFOV-PAPER/figures/patient_mips_safov.{pdf,png}
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "TDT-LAFOV"))
import alpha_calibration as ac          # noqa: E402
import make_patient_mip_figure as lafov_mip   # noqa: E402  (_load_volume)
import alpha_calibration_safov as acs   # noqa: E402

OUT = HERE / "TDT-SAFOV-PAPER" / "figures" / "patient_mips_safov"


def main() -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    root = acs.stage_inputs()
    pdirs = [root / p for p in acs.PATIENTS]
    fig, axes = plt.subplots(1, len(pdirs), figsize=(3.6 * len(pdirs), 6.4))
    colors = {"Kidney": "#2563eb", "SG": "#16a34a", "Body": "0.55", "Lesion": "#dc2626"}
    for k, (ax, pdir) in enumerate(zip(np.atleast_1d(axes), pdirs)):
        frames, geom, _ = ac.discover_frames(pdir / "Recons")
        vol = lafov_mip._load_volume(frames)
        masks = ac.patient_roi_masks(pdir / "Masks", geom)
        mip = vol.max(axis=1)
        dz = abs(float(np.median(np.diff(geom.slice_pos))))
        flip = geom.slice_pos[-1] > geom.slice_pos[0]
        if flip:
            mip = mip[::-1]
        vmax = np.percentile(mip[mip > 0], 99.5)
        ax.imshow(mip, cmap="gray_r", vmin=0, vmax=vmax, aspect=dz / geom.ps_col,
                  interpolation="nearest")
        groups = {"Body": masks["Body"], "Kidney": masks["Kidney"], "SG": masks["SG"],
                  "Lesion": np.any([m for n, m in masks.items() if n.startswith("Lesion")], axis=0)}
        for name, m in groups.items():
            proj = m.any(axis=1).astype(float)
            if flip:
                proj = proj[::-1]
            ax.contour(proj, levels=[0.5], colors=[colors[name]],
                       linewidths=0.6 if name == "Body" else 1.0)
        n_les = sum(n.startswith("Lesion") for n in masks)
        ax.set_title(f"Patient {chr(65 + k)} ({n_les} lesions)", fontsize=10)
        ax.set_axis_off()
    labels = {"Body": "Remainder of body (outline)", "SG": "Salivary glands",
              "Kidney": "Kidneys", "Lesion": "Tumor lesions"}
    handles = [plt.Line2D([], [], color=c, lw=1.5, label=labels[n]) for n, c in colors.items()]
    fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False, fontsize=9)
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(OUT.with_suffix(".png"), dpi=200, bbox_inches="tight")
    print("Wrote", OUT.with_suffix(".pdf"))


if __name__ == "__main__":
    main()
