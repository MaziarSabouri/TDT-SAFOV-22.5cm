"""Two-page protocol summary: the new 22.5-cm results only, no comparison with
any earlier version.  Numbers come from numbers22.json (report22.py, no-prior tree)."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
os.environ["TDT_FIT_PRIOR"] = "0"
import safov_config as scfg, safov_geometry as geo
import tdt_config as tcfg

N = json.load(open(f"{HERE}/numbers22.json"))            # no prior: the basis of this document
WP = json.load(open(f"{HERE}/numbers22_prior.json"))     # with prior: comparison only
R = ["Kidney", "SG", "TumorRest", "Tumor1"]
LAB = {"Kidney": "Kidneys", "SG": "Salivary glands",
       "TumorRest": "RTB", "Tumor1": "Primary tumour"}

sel, m = N["selected"], N["selected"]["clinical42"]
gain, iv, pw = N["late_gain_selected"], N["interval_selected"], N["power_selected"]["curve"]
LATE_H, DYN_END = sel["late_h"], sel["dyn_min"]
SOC0, SOC1 = scfg.SOC_START_MIN, scfg.SOC_START_MIN + scfg.LATE_SCAN_DUR_MIN
LATE_MAX_H = tcfg.late_start_max_h("68Ga")
T_HALF_MIN = LATE_MAX_H / tcfg.LATE_START_MAX_HALF_LIVES * 60.0

cser = sorted((v["n_passes"], v) for k, v in N["passes"]["C"].items()
              if k.startswith("dyn+late|") and "D" in v["criteria"].split(","))
kid = [v["clinical42"]["Kidney"] for _, v in cser]
rtb = [v["clinical42"]["TumorRest"] for _, v in cser]

dynf = geo.dynamic_frames(sel["n_passes"], scfg.BED_ORDER, sel["start_min"])
socf, latef = geo.soc_frames(scfg.BED_ORDER), geo.late_frames(LATE_H * 60.0, scfg.BED_ORDER)
ORGAN = {0: "Salivary glands", 2: "Kidneys", 3: "Primary tumour"}

L = []; A = L.append
A(r"\documentclass[9pt,a4paper]{extarticle}")
A(r"\usepackage[margin=1.6cm]{geometry}")
A(r"\usepackage[T1]{fontenc}\usepackage[utf8]{inputenc}")
A(r"\usepackage{booktabs,array,amsmath,caption,enumitem,float,graphicx}")
A(r"\floatplacement{table}{H}")
A(r"\newcommand{\iso}[2]{\textsuperscript{#1}#2}")
A(r"\setlength{\parskip}{0.15em}\setlength{\parindent}{0pt}")
A(r"\captionsetup{font=small,labelfont=bf,skip=2pt}")
A(r"\setlist[itemize]{leftmargin=1.2em,itemsep=1pt,topsep=2pt}")
A(r"\setlist[enumerate]{leftmargin=1.5em,itemsep=2pt,topsep=2pt}")
A(r"\pagestyle{empty}")
A(r"\begin{document}")
A(r"{\large\bfseries Imaging protocol for \iso{68}{Ga}-PSMA dosimetry on a 22.5-cm PET/CT}\\[2pt]")
A(r"{\small Virtual theranostic trial, 22.5-cm SAFOV geometry \quad\textbar\quad 18 December 2026}")
A(r"\vspace{2pt}\hrule\vspace{4pt}")

A(rf"""
To predict [\iso{{177}}{{Lu}}]Lu-PSMA therapy doses from a \iso{{68}}{{Ga}}-PSMA-11 PET on a
22.5-cm scanner, acquire \textbf{{three whole-body passes}}. The patient is positioned
before injection with the field of view starting at the top of the head; six
{scfg.BED_LENGTH_CM:.1f}-cm beds cover {scfg.N_BEDS*scfg.BED_LENGTH_CM:.0f}~cm, head to
mid-thigh. Keep the same bed positions and the same head-to-toe order in every pass.
""")
A(r"\begin{enumerate}")
A(rf"""\item \textbf{{Dynamic pass}} --- starts at the moment of injection. Six beds, 1-min
slot each (45~s acquisition + 15~s bed move): {DYN_END:.0f}~min in total.""")
A(rf"""\item \textbf{{Routine static pass}} --- at {SOC0:.0f}~min p.i., the scan you already
acquire. Six beds, 2.5-min slot each (135~s acquisition + 15~s move):
{scfg.LATE_SCAN_DUR_MIN:.0f}~min, {SOC0:.0f}--{SOC1:.0f}~min p.i. No extra scanner time.""")
A(rf"""\item \textbf{{Delayed pass}} --- same {scfg.LATE_SCAN_DUR_MIN:.0f}-min format,
starting {LATE_H:.2f}~h after injection.""")
A(r"""\item \textbf{PET-to-therapy interval} --- as soon as practical, within 6 weeks.""")
A(r"\end{enumerate}")
A(rf"""
Beyond current practice this adds one {DYN_END:.0f}-min pass at injection and one
{scfg.LATE_SCAN_DUR_MIN:.0f}-min pass later the same day.
""")

A(r"\begin{table}[H]\centering\small")
A(r"\caption{Acquisition schedule. Times are minutes after injection unless marked h.}")
A(r"\begin{tabular}{@{}l l l l l l@{}}\toprule")
A(r"Bed & Axial range (cm) & Main organ & Dynamic (min) & Routine (min) & Delayed (h) \\ \midrule")
for i in range(scfg.N_BEDS):
    A(rf"B{i+1} & {i*scfg.BED_LENGTH_CM:.1f}--{(i+1)*scfg.BED_LENGTH_CM:.1f} & "
      rf"{ORGAN.get(i,'--')} & {dynf[i].start_s/60:.2f}--{dynf[i].end_s/60:.2f} & "
      rf"{socf[i].start_s/60:.2f}--{socf[i].end_s/60:.2f} & "
      rf"{latef[i].start_s/3600:.3f}--{latef[i].end_s/3600:.3f} \\")
A(r"\bottomrule\end{tabular}\end{table}")

A(r"\begin{table}[H]\centering\small")
A(r"\caption{Predicted accuracy, clinical scenario, therapy 42 days after the PET, 300 virtual patients.}")
A(r"\begin{tabular}{@{}l r r@{}}\toprule")
A(r"Region & MAPE (\%) & Median relative error (\%) [IQR] \\ \midrule")
for r in R:
    A(rf"{LAB[r]} & {m[r]['mape']:.1f} & {m[r]['median']:.1f} [{m[r]['q1']:.1f}, {m[r]['q3']:.1f}] \\")
A(r"\bottomrule\end{tabular}\end{table}")
A(rf"""
The predictions are close to unbiased --- every median is within
{max(abs(m[r]['median']) for r in R):.1f}\,\% of zero --- but the spread is wide,
especially for the primary tumour, so single-patient predictions remain uncertain.
RTB is the remaining tumour burden, i.e.\ all lesions other than the primary.
""")

A(r"\textbf{Why the delayed pass.}")
A(rf"""
\iso{{68}}{{Ga}} has a {T_HALF_MIN:.0f}-min half-life. Delayed starts were searched up to
ten physical half-lives ({LATE_MAX_H:.2f}~h); the optimum is interior at {LATE_H:.2f}~h,
and profiling the design criteria all the way to 168~h does not move it. The delayed pass
is the only late sample, so without it the slow part of the kinetics --- how quickly the
kidneys and salivary glands release the tracer --- cannot be recovered from the images.
Every protocol without a delayed pass was rejected.
""")
A(r"\begin{table}[H]\centering\small")
A(r"\caption{Effect of the delayed pass. MAPE (\%), clinical scenario at 42 days, paired Wilcoxon over 300 patients.}")
A(r"\begin{tabular}{@{}l r r r r@{}}\toprule")
A(r"Protocol & " + " & ".join(LAB[r] for r in R) + r" \\ \midrule")
A(r"Without the delayed pass & " + " & ".join(f"{gain[r]['mape_a']:.1f}" for r in R) + r" \\")
A(r"With the delayed pass & " + " & ".join(f"{gain[r]['mape_b']:.1f}" for r in R) + r" \\")
A(r"\textit{Difference} & " + " & ".join(f"{gain[r]['mape_b']-gain[r]['mape_a']:+.1f}" for r in R) + r" \\")
A(r"$p$ & " + " & ".join(("$<$0.001" if gain[r]['p'] < 0.001 else f"{gain[r]['p']:.3f}") for r in R) + r" \\")
A(r"\bottomrule\end{tabular}\end{table}")

A(r"\textbf{Why only one dynamic pass.}")
A(rf"""
With the routine pass and the delayed pass in place, further dynamic passes change little:
over 1 to 10 passes the kidney error stays between {min(kid):.1f} and {max(kid):.1f}\,\%.
Only RTB improves, from {rtb[0]:.1f}\,\% with one pass to {min(rtb):.1f}\,\% at best. If
RTB accuracy is a priority, four or five passes instead of one buys about
{rtb[0]-min(rtb[3:5]):.1f} points there and nothing elsewhere.
""")

A(r"\begin{figure}[H]\centering")
A(r"\includegraphics[width=0.90\textwidth]{figures/mape_vs_passes.pdf}")
A(r"\caption{MAPE against the number of dynamic passes, with and without the routine "
  r"pass at 60~min and with and without the delayed pass. Once both static passes are "
  r"present (dashed, solid markers) the curves are flat: extra dynamic passes add "
  r"little. One dynamic-only point lies off scale in the tumour panel (one pass, "
  r"no delayed pass: 354.7\%).}")
A(r"\end{figure}")

A(r"\textbf{PET-to-therapy interval.}")
A(r"\begin{table}[H]\centering\small")
A(r"\caption{MAPE (\%) against the interval between the PET and the first therapy cycle.}")
A(r"\begin{tabular}{@{}c r r r r@{}}\toprule")
A(r"Interval (days) & " + " & ".join(LAB[r] for r in R) + r" \\ \midrule")
for dt in ("0", "28", "42", "56", "84"):
    b = r"\bfseries " if dt == "42" else ""
    A(rf"{b}{dt} & " + " & ".join(f"{b}{iv[dt][r]:.1f}" for r in R) + r" \\")
A(r"\bottomrule\end{tabular}\end{table}")
d0, d84 = iv["0"], iv["84"]
A(rf"""
From same-day to 12 weeks the errors grow by {d84['Kidney']-d0['Kidney']:.1f} (kidneys),
{d84['SG']-d0['SG']:.1f} (salivary glands), {d84['TumorRest']-d0['TumorRest']:.1f} (RTB)
and {d84['Tumor1']-d0['Tumor1']:.1f} (primary tumour) points. Only tumour growth changes
with the interval in the model, so real effects are probably larger: progression, renal
function and intervening treatment are not modelled. Record the actual interval for every
patient.
""")

A(r"\textbf{Testing the prediction.}")
A(rf"""
The delayed pass only adds data, so each patient's dose can be predicted twice --- with and
without it --- and both compared with post-therapy SPECT/CT dosimetry. The chance of
detecting the simulated gain (paired Wilcoxon, $p<0.05$), resampled from the 300 virtual
patients:
""")
A(r"\begin{table}[H]\centering\small")
A(r"\begin{tabular}{@{}c r r r r@{}}\toprule")
A(r"Patients & " + " & ".join(LAB[r] for r in R) + r" \\ \midrule")
for n in ("20", "30", "50", "100"):
    A(rf"{n} & " + " & ".join(f"{100*pw[r][n]:.0f}\\%" for r in R) + r" \\")
A(r"\bottomrule\end{tabular}\end{table}")
A(r"""
About 20--30 patients suffice for the salivary glands and roughly 50 for the kidneys and
RTB. The primary-tumour gain cannot be shown at a feasible size. These figures assume the
reference dose is exact, so they are optimistic.
""")

A(r"\textbf{What the prediction needs from the images.}")
A(r"\begin{itemize}")
A(r"\item Reconstruct every bed of every pass separately, keeping its true start time and duration.")
A(r"\item Log the injection time and the actual start and duration of each bed; the fit uses recorded times, not the nominal schedule.")
A(r"\item Segment the salivary glands, kidneys, primary tumour and other lesions on each bed image.")
A(r"\item Use the same reconstruction settings for all three passes.")
A(r"\end{itemize}")

def _find(D, name):
    for k, v in D.items():
        if isinstance(v, dict) and v.get("protocol") == name and v.get("mode") == "dyn+late":
            return v
wp = _find(WP, sel["protocol"])["clinical42"]
wsel, wgain = WP["selected"], WP["late_gain_selected"]

A(r"\textbf{With and without the population prior.}")
A(rf"""
Every number above comes from fits using only the patient's own images: the published
population prior describes [\iso{{177}}{{Lu}}]Lu-PSMA-617, not PSMA-11.
""")
A(r"\begin{table}[H]\centering\small")
A(r"\caption{The recommended protocol fitted without and with the population prior. Clinical scenario at 42 days.}")
A(r"\begin{tabular}{@{}l r l r l@{}}\toprule")
A(r"& \multicolumn{2}{c}{No prior (used here)} & \multicolumn{2}{c}{With prior} \\")
A(r"\cmidrule(lr){2-3}\cmidrule(lr){4-5}")
A(r"Region & MAPE (\%) & Median [IQR] & MAPE (\%) & Median [IQR] \\ \midrule")
for r in R:
    A(rf"{LAB[r]} & {m[r]['mape']:.1f} & {m[r]['median']:.1f} [{m[r]['q1']:.1f}, {m[r]['q3']:.1f}] "
      rf"& {wp[r]['mape']:.1f} & {wp[r]['median']:.1f} [{wp[r]['q1']:.1f}, {wp[r]['q3']:.1f}] \\")
A(r"\bottomrule\end{tabular}\end{table}")
A(rf"""
The prior lowers every MAPE and pays with bias: doses are underestimated by a median of
{abs(wp['Kidney']['median']):.1f}\,\% (kidneys), {abs(wp['TumorRest']['median']):.1f}\,\% (RTB) and
{abs(wp['Tumor1']['median']):.1f}\,\% (primary tumour), against
{max(abs(m[r]['median']) for r in R):.1f}\,\% here. It also makes the delayed pass look dispensable
(kidney gain {gain['Kidney']['mape_a']-gain['Kidney']['mape_b']:.1f} $\rightarrow$
{wgain['Kidney']['mape_a']-wgain['Kidney']['mape_b']:.1f} points), because it supplies the late
kinetics the delayed pass is there to measure.
""")

A(r"\textbf{Caveats.}")
A(r"\begin{itemize}\small")
A(rf"""\item \textbf{{Red marrow is not assessed.}} Red-marrow dose here is driven by the
plasma curve, whose parameters are not fitted, so its error is near zero by construction
and says nothing about the protocol.""")
A(r"""\item \textbf{PSMA-11 versus PSMA-617.} Simulations use \iso{68}{Ga}-PSMA-617 kinetics.
No prior means no PSMA-617 population values enter a prediction, but the model structure and
parameter bounds still do, so absolute errors will differ for PSMA-11.""")
A(r"""\item \textbf{Simulation only.} Virtual patients from published PBPK populations;
not checked against measured doses.""")
A(rf"""\item \textbf{{Noise.}} Noise coefficients were measured on a 26-cm reconstruction
and applied to 22.5-cm beds; if sensitivity scales with axial length the true noise is
about 7\,\% higher. The routine pass is assumed to last
{scfg.LATE_SCAN_DUR_MIN:.0f}~min; a shorter one is noisier as $1/\sqrt{{\Delta t}}$.""")
A(r"\end{itemize}")
A(r"\end{document}")

open(f"{HERE}/protocol_22.5cm_short.tex", "w").write("\n".join(L))
print("wrote", f"{HERE}/protocol_22.5cm_short.tex")
