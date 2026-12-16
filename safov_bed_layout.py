"""Bed fractions of the RTB and the remainder of body for a step-and-shoot SAFOV.

Used for the 26-cm geometry (6 × 26 cm = 156 cm from the vertex).  Every
region is a segment along the body axis (cm from the vertex of a 175-cm man,
supine, arms along the body).  Its mass (remainder of body) or lesion volume
(RTB) is spread uniformly along that segment, and the fraction inside bed b is
the length of the overlap divided by the segment length.

Landmarks (fractions of the height H above the floor, Drillis & Contini, as
tabulated in Winter, Biomechanics and Motor Control of Human Movement, 4th ed.,
2009, Fig. 4.1).  These fractions are internally consistent: shoulder − upper
arm = elbow, elbow − forearm = wrist, hip − thigh = knee, knee − shank = ankle.
    shoulder 0.818 H, elbow 0.630 H, wrist 0.485 H, fingertip 0.377 H
    (wrist − hand length 0.108 H), hip (greater trochanter) 0.530 H,
    knee 0.285 H, ankle 0.039 H
Spine: vertebral column lengths of the adult male (Gray's Anatomy: cervical
12.5 cm, thoracic 28 cm, lumbar 18 cm, sacrum + coccyx 12.5 cm), each vertebra
of a region equally long.  The thoracic, lumbar and sacrococcygeal parts are
scaled to fit between C7/T1 at shoulder level and the coccyx tip at the level of
the greater trochanter (pubic symphysis); the cervical part uses the same
scale.  Vertebral levels of the trunk landmarks: suprasternal notch T2/T3,
xiphisternal joint T9, umbilicus L3/L4 disc, iliac crest L4.

Organs (fixed beds, checked against these landmarks): SG < 21 cm → B1; kidneys
T12–L3 ≈ 54–65 cm → B3 (52–78 cm); prostate at the pubic symphysis ≈ 82 cm → B4
(78–104 cm).
"""
from __future__ import annotations

import numpy as np

H_CM = 175.0
N_BEDS = 6

# ── Landmarks (cm from the vertex) ───────────────────────────────────────────
def _from_vertex(frac_of_height: float) -> float:
    return (1.0 - frac_of_height) * H_CM


SHOULDER = _from_vertex(0.818)
ELBOW = _from_vertex(0.630)
WRIST = _from_vertex(0.485)
FINGERTIP = _from_vertex(0.485 - 0.108)
HIP = _from_vertex(0.530)
KNEE = _from_vertex(0.285)
ANKLE = _from_vertex(0.039)

_CERV, _THOR, _LUMB, _SACR = 12.5, 28.0, 18.0, 12.5            # Gray's Anatomy, cm
_SCALE = (HIP - SHOULDER) / (_THOR + _LUMB + _SACR)             # projected / curved length
C1_TOP = SHOULDER - _CERV * _SCALE
T1_TOP = SHOULDER
L1_TOP = T1_TOP + _THOR * _SCALE
S1_TOP = L1_TOP + _LUMB * _SCALE


def thoracic(level: float) -> float:
    """Position of the top of thoracic vertebra ``level`` (1 … 13 = L1 top)."""
    return T1_TOP + (level - 1) * _THOR * _SCALE / 12


def lumbar(level: float) -> float:
    """Position of the top of lumbar vertebra ``level`` (1 … 6 = S1 top)."""
    return L1_TOP + (level - 1) * _LUMB * _SCALE / 5


SUPRASTERNAL = thoracic(2.5)
XIPHOID = thoracic(9)
UMBILICUS = lumbar(4)            # L3/L4 disc
ILIAC_CREST = lumbar(4.5)        # L4


# ── Overlap with beds ────────────────────────────────────────────────────────
def bed_edges(bed_length_cm: float, n_beds: int = N_BEDS) -> np.ndarray:
    return np.arange(n_beds + 1) * bed_length_cm


def split(start: float, end: float, edges: np.ndarray) -> np.ndarray:
    """Fractions of a uniform segment [start, end] in each bed, plus 'outside' (last)."""
    inside = np.array([max(0.0, min(end, b) - max(start, a)) for a, b in zip(edges[:-1], edges[1:])])
    inside /= end - start
    return np.append(inside, 1.0 - inside.sum())


# ── RTB: skeletal tumour volume (% of the RTB) ───────────────────────────────
# Same volumes as the 22.5-cm geometry: Perk et al. 2015 (pelvis 31, thoracic
# spine 18, ribs 8 % of lesion volume); the other 43 % in proportion to the
# lesion counts of Wang et al. 2015 at the sites not covered by Perk (skull
# 3.25, cervical + lumbar vertebrae 25.8·(0.12 + 0.38), sternum/scapulae/
# clavicles 35.1/3, limbs 7.25; vertebrae split by ICRP red-marrow content, ribs
# = 2/3 of the thoracic bones, limbs 60 % femora / 40 % humeri).
_W = 43.0 / (3.25 + 25.8 * 0.50 + 35.1 / 3 + 7.25)
RTB_SITES: dict[str, tuple[float, float, float]] = {        # name: (% volume, start, end)
    "skull":                (3.25 * _W,                 0.0, C1_TOP),
    "cervical spine":       (25.8 * 0.12 * _W,          C1_TOP, T1_TOP),
    "thoracic spine":       (18.0,                      T1_TOP, L1_TOP),
    "ribs":                 (8.0,                       T1_TOP, L1_TOP),   # posterior attachments T1–T12
    "sternum/scap./clav.":  (35.1 / 3 * _W,             T1_TOP, XIPHOID),
    "humeri":               (7.25 * 0.40 * _W,          SHOULDER, ELBOW),
    "lumbar spine":         (25.8 * 0.38 * _W,          L1_TOP, S1_TOP),
    "pelvis: ilium+sacrum": (31.0 * 0.75,               ILIAC_CREST, HIP),
    "pelvis: isch./pub./acet.": (31.0 * 0.25,           HIP - 1e-6, HIP),  # at/below the hip joint: one bed
    "femora":               (7.25 * 0.60 * _W,          HIP, KNEE),
}

# ── Remainder of body: segmental mass (% body mass, de Leva 1996, male) ──────
ROB_SEGMENTS: dict[str, tuple[float, float, float]] = {
    "head+neck":     (6.94,       0.0, SHOULDER),
    "upper trunk":   (15.96,      SHOULDER, XIPHOID),
    "middle trunk":  (16.33,      XIPHOID, UMBILICUS),
    "lower trunk":   (11.17,      UMBILICUS, HIP),
    "upper arms":    (2 * 2.71,   SHOULDER, ELBOW),
    "forearms":      (2 * 1.62,   ELBOW, WRIST),
    "hands":         (2 * 0.61,   WRIST, FINGERTIP),
    "thighs":        (2 * 14.16,  HIP, KNEE),
    "shanks":        (2 * 4.33,   KNEE, ANKLE),
    "feet":          (2 * 1.37,   ANKLE, H_CM),
}


def fractions(sites: dict[str, tuple[float, float, float]], bed_length_cm: float) -> np.ndarray:
    """Mean fraction per bed (N_BEDS) and outside (last), normalised to the total."""
    edges = bed_edges(bed_length_cm)
    tot = np.zeros(N_BEDS + 1)
    for share, a, b in sites.values():
        tot += share * split(a, b, edges)
    return tot / tot.sum()


def layout(bed_length_cm: float) -> dict:
    rtb = fractions(RTB_SITES, bed_length_cm)
    rob = fractions(ROB_SEGMENTS, bed_length_cm)
    return {"rtb": rtb[:N_BEDS], "rtb_outside": rtb[N_BEDS],
            "rob": rob[:N_BEDS], "rob_outside": rob[N_BEDS]}


if __name__ == "__main__":
    print(f"landmarks (cm from vertex): C1 {C1_TOP:.1f}  T1/shoulder {T1_TOP:.1f}  "
          f"suprasternal {SUPRASTERNAL:.1f}  xiphoid {XIPHOID:.1f}  L1 {L1_TOP:.1f}  "
          f"umbilicus {UMBILICUS:.1f}  iliac crest {ILIAC_CREST:.1f}  S1 {S1_TOP:.1f}  "
          f"hip {HIP:.1f}  elbow {ELBOW:.1f}  wrist {WRIST:.1f}  fingertip {FINGERTIP:.1f}  "
          f"knee {KNEE:.1f}  ankle {ANKLE:.1f}")
    print(f"kidneys T12–L3: {thoracic(12):.1f}–{lumbar(4):.1f} cm")
    for L in (22.5, 26.0):
        lay = layout(L)
        edges = bed_edges(L)
        print(f"\n{L} cm beds: " + "  ".join(f"B{i+1} {edges[i]:.1f}–{edges[i+1]:.1f}" for i in range(N_BEDS)))
        print("  RTB %: " + "  ".join(f"{100*x:5.2f}" for x in lay["rtb"]) + f"   outside {100*lay['rtb_outside']:.2f}")
        print("  RoB %: " + "  ".join(f"{100*x:5.2f}" for x in lay["rob"]) + f"   outside {100*lay['rob_outside']:.2f}")
