"""Show the SAFOV sampling of one validation patient.

Top: bed-position timeline of the dynamic passes.  Below, one row per region:
the true whole-compartment TAC and the noisy per-bed observations divided by
their bed fraction w (so every bed's sample sits on the same curve; its
error bar grows as 1/√w).  Dynamic passes only.

Usage:  python plot_patient_sampling.py [--patient 0] [--passes 10] [--late-h 2.0]
        [--tracer 68Ga] [--out figures/patient_sampling.png]
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import safov_config as scfg
import safov_common as sc
import safov_geometry as sg
import inverse_problem_sweep as ips

tdt = scfg.tdt
REGION_LABEL = {"SG": "Salivary glands", "Kidney": "Kidneys", "Tumor1": "Primary tumor",
                "TumorRest": "RTB", "Rest+Blood": "RoB + blood"}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--patient", type=int, default=0)
    ap.add_argument("--passes", type=int, default=10)
    ap.add_argument("--late-h", type=float, default=2.0)
    ap.add_argument("--tracer", default="68Ga")
    ap.add_argument("--out", type=Path, default=scfg.HERE / "figures" / "patient_sampling.png")
    a = ap.parse_args()

    tracer_name = next(t for t in scfg.TRACERS + [("x", a.tracer, "177Lu")] if t[1] == a.tracer)[0]
    gen = sc.make_generator(a.tracer, "177Lu")
    od = sc.validation_cohort(gen)[a.patient]
    noise = scfg.noise_config(a.tracer)
    frames = sg.protocol_frames(a.passes, a.late_h * 60.0)
    pet_stop, pet_time, pet_bp = ips._pet_sim_params([(f.start_s, f.end_s, f.dur_s) for f in frames])
    gt = gen.simulate_data(tdt.locate_sbml(), od, tdt.COMPARTMENTS, pet_time=pet_time,
                           pet_breakpoints=pet_bp, spect_stop=10, spect_steps=11)["PET_GT"]
    fr = scfg.bed_fractions("validation", a.patient)
    obs = sg.build_observations(gt, frames, fr, noise,
                                ("SAFOV", tdt.MEASUREMENT_NOISE_SEED, tracer_name, a.patient))

    colors = plt.get_cmap("tab10").colors
    plt.rcParams.update({"font.size": 14, "axes.labelsize": 15, "xtick.labelsize": 13,
                         "ytick.labelsize": 13, "legend.fontsize": 11.5})
    n_reg = len(tdt.COMPARTMENTS)
    fig = plt.figure(figsize=(12, 2.6 + 2.6 * n_reg), layout="constrained")
    gs = fig.add_gridspec(n_reg + 1, 1, height_ratios=[1.1] + [1] * n_reg)
    t_end = sg.dyn_end_min(a.passes)

    ax0 = fig.add_subplot(gs[0])
    for f in frames:
        if f.kind == "dyn":
            ax0.barh(f.bed, f.dur_s / 60, left=f.start_s / 60, color=colors[f.bed], edgecolor="k", lw=0.3)
    ax0.set_yticks(range(scfg.N_BEDS), [f"B{b + 1}" for b in range(scfg.N_BEDS)])
    ax0.invert_yaxis()
    ax0.set_xlim(0, t_end)
    ax0.set_ylabel("Bed position")

    axes = []
    for r, region in enumerate(tdt.COMPARTMENTS):
        t = np.asarray(gt[region]["Timepoints"])
        y = np.asarray(gt[region]["Activity"])
        o = obs[region]
        w = o["Scale"]
        yy, ee = o["Activity"] / w, o["SD"] / w
        ax = fig.add_subplot(gs[r + 1], sharex=ax0)
        axes.append(ax)
        m = t <= t_end
        ax.plot(t[m], y[m], color="0.3", lw=1.4, label="True (whole region)")
        sel = np.array([k == "dyn" for k in o["Kind"]])
        for b in np.unique(o["Bed"][sel]):
            mb = sel & (o["Bed"] == b)
            ax.errorbar(o["Timepoints"][mb], yy[mb], yerr=ee[mb], fmt="o", ms=5,
                        color=colors[b], capsize=2, lw=1,
                        label=f"B{b + 1} ($w$ = {fr[region][b]:.2f})")
        ax.set_ylabel(f"{REGION_LABEL[region]}\n(MBq)")
        many = region in ("TumorRest", "Rest+Blood")
        ax.legend(ncol=4 if many else 2, loc="lower right" if region == "TumorRest" else "best",
                  framealpha=0.9)
        ax.grid(alpha=0.25)
    for ax in [ax0] + axes[:-1]:
        ax.tick_params(labelbottom=False)
    axes[-1].set_xlabel("Time after injection (min)")
    a.out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(a.out, dpi=200)
    print(f"→ {a.out}")
    for region in tdt.COMPARTMENTS:
        print(f"  {region:11s} w = {np.round(fr[region], 3)}  Σ = {fr[region].sum():.3f}  "
              f"n_obs = {len(obs[region]['Timepoints'])}")


if __name__ == "__main__":
    main()
