"""SAFOV frame schedules, per-bed observations and Fisher information.

A *frame* is one bed position acquired once: ``Frame(bed, start_s, end_s)``.
Every region k contributes, in a frame of bed b, the observation
    y = w_{k,b} · Ā_k(frame) + ε,   Var ε = α_k² · w_{k,b} Ā_k · T_ref / Δt
(Ā_k = frame-averaged activity of the whole compartment, not decay corrected).
Regions with w_{k,b} = 0 are not observed in that frame.

The same frame average (cumulative trapezoid) is used for the ground truth,
the Fisher information and the CGN prediction
(``ClusterGaussNewton._frame_average_series``).
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Mapping, Sequence

import numpy as np

import safov_config as scfg

COMPARTMENTS: list[str] = scfg.tdt.COMPARTMENTS


@dataclass(frozen=True)
class Frame:
    bed: int          # 0 = head … N_BEDS-1 = knees
    start_s: float    # p.i. [s]
    end_s: float      # p.i. [s]
    kind: str         # "dyn" | "late"
    pass_idx: int     # 0-based pass number (late scan: -1)

    @property
    def dur_s(self) -> float:
        return self.end_s - self.start_s

    @property
    def mid_min(self) -> float:
        return 0.5 * (self.start_s + self.end_s) / 60.0


# ── Schedules ────────────────────────────────────────────────────────────────
def dynamic_frames(n_passes: int, order: str = scfg.BED_ORDER,
                   start_min: float = 0.0) -> list[Frame]:
    """Multi-pass whole-body dynamic scan (45 s per bed, 15-s move).

    The first pass starts at ``start_min`` p.i. (0 = injection; arm D shifts it).
    """
    seq = scfg.bed_sequence(order)
    slot, acq = scfg.DYN_BED_TIME_S, scfg.DYN_ACQ_TIME_S
    t_first = float(start_min) * 60.0
    frames = []
    for p in range(int(n_passes)):
        for j, b in enumerate(seq):
            t0 = t_first + (p * scfg.N_BEDS + j) * slot  # acquisition starts the slot,
            frames.append(Frame(b, t0, t0 + acq, "dyn", p))   # then the bed moves
    return frames


def _static_pass(start_min: float, kind: str, order: str) -> list[Frame]:
    """One whole-body static pass (2.5-min slots: 135 s acquisition + 15-s move)."""
    seq = scfg.bed_sequence(order)
    slot, acq = scfg.LATE_BED_TIME_S, scfg.LATE_ACQ_TIME_S
    t_start = float(start_min) * 60.0
    return [Frame(b, t_start + j * slot, t_start + j * slot + acq, kind, -1)
            for j, b in enumerate(seq)]


def late_frames(start_min: float, order: str = scfg.BED_ORDER) -> list[Frame]:
    """One whole-body delayed pass."""
    return _static_pass(start_min, "late", order)


def soc_frames(order: str = scfg.BED_ORDER) -> list[Frame]:
    """The standard-of-care whole-body pass at SOC_START_MIN (delayed-pass format)."""
    return _static_pass(scfg.SOC_START_MIN, "soc", order)


def protocol_frames(n_passes: int, late_start_min: float | None = None,
                    order: str = scfg.BED_ORDER, start_min: float = 0.0,
                    soc: bool = False) -> list[Frame]:
    frames = dynamic_frames(n_passes, order, start_min)
    if soc:
        frames += soc_frames(order)
    if late_start_min is not None:
        frames += late_frames(late_start_min, order)
    return frames


def dyn_end_min(n_passes: int, start_min: float = 0.0) -> float:
    return float(start_min) + float(n_passes) * scfg.PASS_DURATION_MIN


def base_end_min(n_passes: int, start_min: float = 0.0, soc: bool = False) -> float:
    """End of the last slot before the delayed pass (dynamic passes and/or SoC pass)."""
    ends = [dyn_end_min(n_passes, start_min)] if n_passes else []
    if soc:
        ends.append(scfg.SOC_START_MIN + scfg.LATE_SCAN_DUR_MIN)
    return max(ends)


def late_start_grid_from(base_end: float, late_max_h: float) -> np.ndarray:
    """Candidate delayed-pass starts [min p.i.]: base end + 30 min … late_max_h, every 0.5 h."""
    first = float(base_end) + scfg.LATE_GAP_AFTER_DYN_MIN
    last = float(late_max_h) * 60.0
    if first > last:
        raise ValueError(f"First late start {first} min is after the latest start {last} min")
    return np.arange(first, last + 1e-9, scfg.LATE_START_STEP_H * 60.0)


def late_start_grid_min(n_passes: int, late_max_h: float) -> np.ndarray:
    """Candidate delayed starts after N passes from injection (arm A)."""
    return late_start_grid_from(dyn_end_min(n_passes), late_max_h)


# ── Protocol arms (names shared by every script) ─────────────────────────────
def base_protocols(arms=None) -> list[dict]:
    """Every protocol without the delayed pass: arm, n_passes, start_min, soc, folder."""
    arms = scfg.ARMS if arms is None else arms
    out = []
    if "A" in arms:
        out += [dict(arm="A", n_passes=n, start_min=0.0, soc=False) for n in scfg.N_PASSES_GRID]
    if "B" in arms:
        out.append(dict(arm="B", n_passes=0, start_min=0.0, soc=True))
    if "C" in arms:
        out += [dict(arm="C", n_passes=n, start_min=0.0, soc=True) for n in scfg.SOC_PASSES_GRID]
    if "D" in arms:
        out += [dict(arm="D", n_passes=n, start_min=float(t0), soc=False)
                for t0 in scfg.SHIFT_STARTS_MIN for n in scfg.N_PASSES_GRID]
    for b in out:
        b["folder"] = protocol_name(b)
        b["base_end_min"] = base_end_min(b["n_passes"], b["start_min"], b["soc"])
    return out


def protocol_name(base: dict, criteria: list[str] | None = None) -> str:
    """Folder name: A p05_30min · B soc · C p05_30min_soc · D p03_t60min (+ _<criteria>)."""
    arm, n, t0 = base["arm"], int(base["n_passes"]), float(base["start_min"])
    if arm == "B":
        name = "soc"
    elif arm == "D":
        name = f"p{n:02d}_t{int(round(t0)):02d}min"
    else:
        name = f"p{n:02d}_{int(dyn_end_min(n))}min" + ("_soc" if arm == "C" else "")
    return name if not criteria else f"{name}_{'_'.join(sorted(criteria))}"


# ── Frame averaging (cumulative trapezoid, identical to CGN) ────────────────
def _cumtrapz(t: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Cumulative trapezoid along axis 0 (y may have trailing dimensions)."""
    dt = np.diff(t).reshape((-1,) + (1,) * (y.ndim - 1))
    out = np.zeros_like(y, dtype=float)
    out[1:] = np.cumsum(0.5 * (y[1:] + y[:-1]) * dt, axis=0)
    return out


def _interp_rows(t: np.ndarray, y: np.ndarray, tq: np.ndarray) -> np.ndarray:
    """Linear interpolation of y (n_t, …) at tq along axis 0."""
    tq = np.clip(np.asarray(tq, float), t[0], t[-1])
    i = np.clip(np.searchsorted(t, tq, side="right") - 1, 0, len(t) - 2)
    f = ((tq - t[i]) / (t[i + 1] - t[i])).reshape((-1,) + (1,) * (y.ndim - 1))
    return y[i] * (1.0 - f) + y[i + 1] * f


def frame_average(t_min: np.ndarray, y: np.ndarray, frames: Sequence[Frame]) -> np.ndarray:
    """Frame averages of y (n_t, …) → (n_frames, …)."""
    t = np.asarray(t_min, float)
    y = np.asarray(y, float)
    cum = _cumtrapz(t, y)
    s = np.array([f.start_s for f in frames]) / 60.0
    e = np.array([f.end_s for f in frames]) / 60.0
    if s.min() < t[0] - 1e-9 or e.max() > t[-1] + 1e-9:
        raise ValueError("frames extend beyond the simulated time grid")
    width = (e - s).reshape((-1,) + (1,) * (y.ndim - 1))
    return (_interp_rows(t, cum, e) - _interp_rows(t, cum, s)) / width


# ── Observations (ground truth → noisy per-bed data for CGN) ────────────────
def frame_noise_z(noise_key: Sequence, region: str, frame: Frame) -> float:
    """Standard-normal draw fixed by (noise_key, region, frame).

    The same patient / region / bed frame always gets the same draw, so an
    N-pass dataset is exactly the first N passes of the 10-pass dataset and
    the dynamic part is shared with the dyn + late protocols (common random
    numbers → paired protocol comparisons).
    """
    seed = scfg.tdt.stable_seed(*noise_key, region, frame.kind, frame.bed,
                                int(round(frame.start_s)))
    return float(np.random.default_rng(seed).standard_normal())


def build_observations(
    pet_gt: Mapping[str, Mapping],
    frames: Sequence[Frame],
    fractions: Mapping[str, np.ndarray],
    noise_cfg: Mapping,
    noise_key: Sequence,
) -> dict[str, dict]:
    """Per-bed noisy observations in PyCNO ``fit_data`` format.

    ``pet_gt[region]`` holds dense ``Timepoints`` [min] and ``Activity`` [MBq]
    of the whole compartment.  Output per region: ``Timepoints`` (frame
    midpoints, min), ``Activity`` (observed part, MBq), ``Durations`` (s),
    ``Scale`` (w of the frame's bed), ``SD`` and ``Bed``.  Negative noisy values
    are clipped to 0, as in TDT.
    """
    T_ref = float(noise_cfg["T_ref"])
    out: dict[str, dict] = {}
    for region in COMPARTMENTS:
        t = np.asarray(pet_gt[region]["Timepoints"], float)
        a = np.asarray(pet_gt[region]["Activity"], float)
        w_bed = np.asarray(fractions[region], float)
        sel = [f for f in frames if w_bed[f.bed] > 0.0]
        if not sel:
            continue
        a_bar = frame_average(t, a, sel)
        w = np.array([w_bed[f.bed] for f in sel])
        dur = np.array([f.dur_s for f in sel])
        mean = w * a_bar
        alpha = float(noise_cfg["alpha"][region])
        sd = alpha * np.sqrt(np.maximum(np.abs(mean), 1e-8) * T_ref / dur)
        z = np.array([frame_noise_z(noise_key, region, f) for f in sel])
        y = np.maximum(mean + sd * z, 0.0)
        out[region] = {
            "Timepoints": np.array([f.mid_min for f in sel]),
            "Activity": y,
            "Durations": dur,
            "Scale": w,
            "SD": sd,
            "Bed": np.array([f.bed for f in sel], dtype=int),
            "Kind": [f.kind for f in sel],
        }
    return out


# ── Fisher information ───────────────────────────────────────────────────────
def frame_fims(
    t_min: np.ndarray,
    tacs: np.ndarray,
    J: np.ndarray,
    frames: Sequence[Frame],
    fractions: Mapping[str, np.ndarray],
    noise_cfg: Mapping,
) -> np.ndarray:
    """Fisher information of every frame, shape (n_frames, p, p).

    ``tacs`` (n_t, n_comp) and ``J`` (n_comp, n_t, p) are whole-compartment
    TACs and their Jacobian ∂TAC/∂ln θ.  A frame of bed b observing region k
    with fraction w contributes
        (w ∂Ā)(w ∂Ā)ᵀ / (α² w Ā T_ref/Δt) = w Δt ∂Ā ∂Āᵀ / (α² Ā T_ref).
    """
    n_comp, _, p = J.shape
    T_ref = float(noise_cfg["T_ref"])
    a_bar = frame_average(t_min, tacs, frames)                      # (n_f, n_comp)
    s_bar = frame_average(t_min, np.moveaxis(J, 1, 0), frames)      # (n_f, n_comp, p)
    beds = np.array([f.bed for f in frames])
    dur = np.array([f.dur_s for f in frames])
    out = np.zeros((len(frames), p, p))
    for i, region in enumerate(COMPARTMENTS):
        w = np.asarray(fractions[region], float)[beds]              # (n_f,)
        alpha = float(noise_cfg["alpha"][region])
        weight = w * dur / (alpha ** 2 * np.maximum(np.abs(a_bar[:, i]), 1e-8) * T_ref)
        s = s_bar[:, i, :]
        out += weight[:, None, None] * s[:, :, None] * s[:, None, :]
    return out
