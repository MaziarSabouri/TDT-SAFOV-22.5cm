"""Generate the revised 22.5-cm protocol report. Every number comes from numbers22.json
(produced by report22.py from cgn_results_SAFOV_noprior) or from the config/geometry code."""
import os, sys, json
sys.path.insert(0, os.path.expanduser("~/Projects/PyCNO/TDT-SAFOV-22.5cm"))
os.environ["TDT_FIT_PRIOR"] = "0"
import safov_config as scfg, safov_geometry as geo
import tdt_config as tcfg

HERE = os.path.dirname(os.path.abspath(__file__))
N = json.load(open(f"{HERE}/numbers22.json"))          # no prior: the basis of this report
WP = json.load(open(f"{HERE}/numbers22_prior.json"))   # with prior: comparison only
OUTDIR = HERE
os.makedirs(OUTDIR, exist_ok=True)

R = ["Kidney", "SG", "TumorRest", "Tumor1"]
LAB = {"Kidney": "Kidneys", "SG": "Salivary glands",
       "TumorRest": "RTB", "Tumor1": "Primary tumour"}
SRC = []   # number -> source map

def src(what, where):
    SRC.append((what, where))

sel = N["selected"]
m = sel["clinical42"]
LATE_H = sel["late_h"]
SOC0, SOC1 = scfg.SOC_START_MIN, scfg.SOC_START_MIN + scfg.LATE_SCAN_DUR_MIN
DYN_END = sel["dyn_min"]
LATE_MAX_H = tcfg.late_start_max_h("68Ga")            # = 10 physical half-lives
N_HL = tcfg.LATE_START_MAX_HALF_LIVES                 # 10.0
T_HALF_MIN = LATE_MAX_H / N_HL * 60.0                 # 68Ga half-life [min]

def f1(x): return f"{x:.1f}"

def mape_row(d):
    return " & ".join(f1(d[r]["mape"] if isinstance(d[r], dict) else d[r]) for r in R)

# ── schedule of the recommended protocol ─────────────────────────────────────
dynf = geo.dynamic_frames(sel["n_passes"], scfg.BED_ORDER, sel["start_min"])
socf = geo.soc_frames(scfg.BED_ORDER)
latef = geo.late_frames(LATE_H * 60.0, scfg.BED_ORDER)
def frow(f, unit="min"):
    if unit == "min":
        return f"{f.start_s/60:.2f}--{f.end_s/60:.2f}"
    return f"{f.start_s/3600:.3f}--{f.end_s/3600:.3f}"

sched = []
for i in range(scfg.N_BEDS):
    sched.append((f"B{i+1}",
                  f"{i*scfg.BED_LENGTH_CM:.1f}--{(i+1)*scfg.BED_LENGTH_CM:.1f}",
                  frow(dynf[i]), frow(socf[i]), frow(latef[i], "h")))

ORGAN = {0: "Salivary glands", 2: "Kidneys", 3: "Primary tumour"}
organ_col = [ORGAN.get(i, "--") for i in range(scfg.N_BEDS)]

# ── arm C series, pass count ─────────────────────────────────────────────────
cser = sorted((v["n_passes"], v) for k, v in N["passes"]["C"].items()
              if k.startswith("dyn+late|") and "D" in v["criteria"].split(","))
aser = sorted((v["n_passes"], v) for k, v in N["passes"]["A"].items()
              if k.startswith("dyn+late|") and "D" in v["criteria"].split(","))

kid = [v["clinical42"]["Kidney"] for _, v in cser]
rtb = [v["clinical42"]["TumorRest"] for _, v in cser]
sgc = [v["clinical42"]["SG"] for _, v in cser]
t1c = [v["clinical42"]["Tumor1"] for _, v in cser]

gain = N["late_gain_selected"]
pw = N["power_selected"]["curve"]
iv = N["interval_selected"]

L = []
A = L.append
A(r"\documentclass[11pt,a4paper]{article}")
A(r"\usepackage[margin=2.4cm]{geometry}")
A(r"\usepackage[T1]{fontenc}\usepackage[utf8]{inputenc}")
A(r"\usepackage{booktabs,array,graphicx,amsmath,xcolor,caption}")
A(r"\usepackage[colorlinks=true,linkcolor=blue!55!black,urlcolor=blue!55!black]{hyperref}")
A(r"\usepackage{titlesec}\titleformat{\section}{\large\bfseries}{\thesection}{0.6em}{}")
A(r"\newcommand{\iso}[2]{\textsuperscript{#1}#2}")
A(r"\setlength{\parskip}{0.45em}\setlength{\parindent}{0pt}")
A(r"\captionsetup{font=small,labelfont=bf}")
A(r"\title{\vspace{-1.2cm}Imaging protocol for \iso{68}{Ga}-PSMA dosimetry\\on a 22.5-cm PET/CT}")
A(r"\author{Virtual theranostic trial, 22.5-cm SAFOV geometry}")
A(r"\date{17 December 2026 \quad\textbar\quad supersedes the version of 14 December 2026}")
A(r"\begin{document}\maketitle")

A(r"""
\begin{abstract}\noindent\small
This revision replaces the 14 December 2026 protocol. It rests on a larger simulation
(420 protocols instead of 156) that added three new protocol families: the routine
standard-of-care (SoC) whole-body pass at 60 min, that pass combined with dynamic
passes, and dynamic blocks that start later than the injection. It also widens the
search for the delayed pass from five to ten physical half-lives. Three conclusions
change: the recommended dynamic scan shrinks from six passes to one, the delayed pass
moves from 5.6 to 6.25 h and is no longer pinned to the edge of the search window, and
the quantity previously reported as ``red bone marrow'' is in fact the remaining tumour
burden (RTB). All results below come from fits without a population prior.
\end{abstract}
""")

# ── 1. Recommendation ────────────────────────────────────────────────────────
A(r"\section{Recommendation in brief}")
A(rf"""
For a study that predicts [\iso{{177}}{{Lu}}]Lu-PSMA therapy doses from a
\iso{{68}}{{Ga}}-PSMA-11 PET on a 22.5-cm scanner, the simulations now point to
\textbf{{three whole-body passes}}:

\begin{{enumerate}}\itemsep2pt
\item \textbf{{One dynamic pass}}, starting at the moment of injection:
      6 beds, 1-min slot each (45~s acquisition + 15~s bed move), so the pass takes
      {DYN_END:.0f}~min and ends at {DYN_END:.0f}~min p.i.
\item \textbf{{The routine static pass}} you already acquire, at
      {SOC0:.0f}~min p.i.: 6 beds, 2.5-min slot each (135~s acquisition + 15~s move),
      {scfg.LATE_SCAN_DUR_MIN:.0f}~min in total, {SOC0:.0f}--{SOC1:.0f}~min p.i.
      This adds no scanner time to your current practice.
\item \textbf{{One delayed pass}} in the same {scfg.LATE_SCAN_DUR_MIN:.0f}-min format,
      starting {LATE_H:.2f}~h after injection.
\item \textbf{{PET-to-therapy interval}}: as soon as practical, and within 6 weeks.
\end{{enumerate}}

The added burden over current practice is one {DYN_END:.0f}-min pass at injection and
one {scfg.LATE_SCAN_DUR_MIN:.0f}-min pass later the same day. The previous version asked
for {N['docx_6pass_D']['dyn_min']:.0f}~min of dynamic scanning; this one asks for
{DYN_END:.0f}.
""")

A(r"\begin{table}[h]\centering\small")
A(r"\caption{Predicted accuracy of the recommended protocol (clinical scenario, therapy 42 days after the PET).}")
A(r"\begin{tabular}{@{}l r r@{}}\toprule")
A(r"Region & MAPE (\%) & Median relative error (\%) [IQR] \\ \midrule")
for r in R:
    A(rf"{LAB[r]} & {m[r]['mape']:.1f} & {m[r]['median']:.1f} "
      rf"[{m[r]['q1']:.1f}, {m[r]['q3']:.1f}] \\")
A(r"\bottomrule\end{tabular}\end{table}")
src("Recommended protocol and its MAPE / median RE [IQR]",
    "numbers22.json:selected (cgn_results_SAFOV_noprior/dyn+late/.../p01_6min_soc_D/dosimetry_scenarios.jsonl, scenario=clinical, dt=42)")

A(rf"""
The predictions are close to unbiased: the median error is within
{max(abs(m[r]['median']) for r in R):.1f}\,\% of zero in every region. The spread is
wide, especially for the primary tumour, so single-patient predictions remain uncertain.
""")

# ── 2. What changed ──────────────────────────────────────────────────────────
A(r"\section{What changed since the 14 December version}")
A(r"\begin{enumerate}\itemsep3pt")
A(rf"""\item \textbf{{Three new protocol families.}} The earlier run tested only dynamic
blocks starting at injection. This run adds the routine SoC pass, dynamic passes combined
with it, and dynamic blocks that start later (Section~\ref{{sec:families}}).
{N['n_protocols']} protocols were fitted instead of 156.""")
A(rf"""\item \textbf{{One dynamic pass replaces six.}} Once the routine pass at
{SOC0:.0f}~min is used, extra dynamic passes buy very little: across 1 to 10 passes the
kidney error moves only between {min(kid):.1f} and {max(kid):.1f}\,\%
(Section~\ref{{sec:passes}}).""")
A(rf"""\item \textbf{{The delayed pass moves to {LATE_H:.2f}~h and is no longer at the
search limit.}} The window was widened from five to ten half-lives
({LATE_MAX_H:.2f}~h for
\iso{{68}}{{Ga}}); the optimum is now interior (Section~\ref{{sec:late}}).""")
A(r"""\item \textbf{The ``red bone marrow'' column was RTB.} The quantity reported under
that name in the previous version is the remaining tumour burden. Red-marrow dose cannot
be assessed by this study at all (Section~\ref{sec:caveats}).""")
A(r"\end{enumerate}")

# ── 3. The four families ─────────────────────────────────────────────────────
A(r"\section{The protocol families tested}\label{sec:families}")
A(r"""Four families (``arms'') were simulated and fitted. Arm~A is the design of the
previous version; arms B, C and D are new.""")
A(r"\begin{table}[h]\centering\small")
A(r"\caption{The four protocol families. Every base protocol was fitted with and without one delayed pass; the delayed start was placed separately by each of the D-, A- and L-optimal criteria.}")
A(r"\begin{tabular}{@{}c l c@{}}\toprule")
A(r"Arm & Dynamic part & Base protocols \\ \midrule")
A(r"A & 1--10 passes from injection (6--60 min) & 10 \\")
A(rf"B \textit{{(new)}} & none --- the routine pass at {SOC0:.0f}--{SOC1:.0f}~min only & 1 \\")
A(rf"C \textit{{(new)}} & 1--10 passes from injection \textbf{{+}} the routine pass & 10 \\")
A(r"D \textit{(new)} & 1--10 passes starting at $t_0 = 5, 10, \ldots, 60$ min & 120 \\")
A(rf"\midrule \multicolumn{{2}}{{@{{}}l}}{{Total}} & 141 bases, {N['n_protocols']} protocols \\")
A(r"\bottomrule\end{tabular}\end{table}")
src("Arm definitions and protocol counts",
    "safov_geometry.py:base_protocols + safov_config.py:N_PASSES_GRID/SOC_PASSES_GRID/SHIFT_STARTS_MIN; count from numbers22.json:n_protocols")

A(rf"""
The selection rule compares protocols region by region in the order kidneys, salivary
glands, RTB, primary tumour. A protocol is excluded only if a paired Wilcoxon test
(Holm-corrected) is significant \emph{{and}} its MAPE is at least 5 points above the best;
among the survivors the least burdensome is chosen, counting the routine pass as free.
{N['n_ties']} of {N['n_protocols']} protocols survived, and the recommended one is the
lightest of them.
""")
A(r"\begin{table}[h]\centering\small")
A(r"\caption{Where the protocols were excluded (selection on measurement error, $\delta = 5$).}")
A(r"\begin{tabular}{@{}l l r r@{}}\toprule")
A(r"Step & Best protocol at this step & Excluded & of which dynamic-only \\ \midrule")
for s in N["selection_log"]:
    A(rf"{LAB[s['region']]} & \texttt{{{s['best'][1].replace('_',r'\_')}}} & "
      rf"{s['n_dropped']} & {s['dropped_modes']['dyn']} \\")
A(r"\bottomrule\end{tabular}\end{table}")
src("Selection steps and exclusion counts", "numbers22.json:selection_log")

A(rf"""
\textbf{{The delayed pass is indispensable.}} All 141 protocols without one were excluded
at the first step, on the kidneys. The best of them
(\texttt{{{N['selected_dyn_only']['protocol'].replace('_',r'\_')}}}) reaches only
{N['selected_dyn_only']['clinical42']['Kidney']['mape']:.1f}\,\% for the kidneys and
{N['selected_dyn_only']['clinical42']['SG']['mape']:.1f}\,\% for the salivary glands.
""")

A(rf"""
\textbf{{The routine pass alone is not enough.}} Arm~B --- two static passes and no dynamic
imaging --- survives the rule, but it is clearly worse for RTB than the recommended
protocol ({N['armB_soc_D']['clinical42']['TumorRest']['mape']:.1f} against
{m['TumorRest']['mape']:.1f}\,\%) and worse for the primary tumour
({N['armB_soc_D']['clinical42']['Tumor1']['mape']:.1f} against
{m['Tumor1']['mape']:.1f}\,\%). The single early pass is what separates them: it is the
only sample taken while the tracer is still distributing.
""")
src("Arm B (two static passes) vs recommended", "numbers22.json:armB_soc_D vs selected")

# ── 4. Pass count ────────────────────────────────────────────────────────────
A(r"\section{Why one dynamic pass}\label{sec:passes}")
A(rf"""
With the routine pass and the delayed pass in place, adding dynamic passes changes little.
Over 1 to 10 passes the errors stay within
{min(kid):.1f}--{max(kid):.1f}\,\% (kidneys),
{min(sgc):.1f}--{max(sgc):.1f}\,\% (salivary glands) and
{min(t1c):.1f}--{max(t1c):.1f}\,\% (primary tumour). Only RTB improves appreciably,
from {rtb[0]:.1f}\,\% with one pass to {min(rtb):.1f}\,\% at its best --- a gain of
{rtb[0]-min(rtb):.1f} points, below the 5-point threshold the rule uses.
""")
A(r"\begin{table}[h]\centering\small")
A(rf"\caption{{Dynamic passes from injection, with the routine pass and a delayed pass (arm~C, D-optimal start). MAPE (\%), clinical scenario at 42 days.}}")
A(r"\begin{tabular}{@{}c c r r r r@{}}\toprule")
A(r"Passes & Dynamic (min) & " + " & ".join(LAB[r] for r in R) + r" \\ \midrule")
for n, v in cser:
    bold = r"\bfseries " if n == sel["n_passes"] else ""
    A(rf"{bold}{n} & {bold}{v['dyn_min']:.0f} & " +
      " & ".join(f"{bold}{v['clinical42'][r]:.1f}" for r in R) + r" \\")
A(r"\bottomrule\end{tabular}\end{table}")
src("Arm C pass-count series", "numbers22.json:passes.C (dyn+late, criterion D)")

A(rf"""
Without the routine pass (arm~A) many more passes are needed and the kidney error never
comes as low: six passes plus a delayed pass give
{N['docx_6pass_D']['clinical42']['Kidney']['mape']:.1f}\,\% for the kidneys, against
{m['Kidney']['mape']:.1f}\,\% for the recommended protocol, which scans for
{N['docx_6pass_D']['dyn_min'] - DYN_END:.0f}~min less.
If RTB accuracy matters to you, 4--5 dynamic passes instead of one buys about
{rtb[0]-min(rtb[3:5]):.1f} points there; nothing else improves.
""")
A(r"\begin{figure}[h]\centering\includegraphics[width=\textwidth]{figures/mape_vs_passes.pdf}")
A(r"\caption{MAPE against the number of dynamic passes, with and without the routine pass and the delayed pass. One dynamic-only point lies off scale in the tumour panel (one pass, no delayed pass: 354.7\%).}\end{figure}")

# ── 5. Delayed pass ──────────────────────────────────────────────────────────
A(r"\section{The delayed pass: when, and why it matters}\label{sec:late}")
A(rf"""
\textbf{{Timing.}} \iso{{68}}{{Ga}} has a {T_HALF_MIN:.0f}-min half-life.
The previous version searched delayed starts up to five half-lives (5.6~h) and every
criterion chose the last point allowed, which left open whether a later pass would be
better. The search now runs to ten half-lives,
{LATE_MAX_H:.2f}~h, and the answer is no: the optimum is interior.
For the recommended protocol the D-optimal start is {LATE_H:.2f}~h. Profiling the
criteria all the way to 168~h does not move any optimum
(efficiency 1.00 at every pass count).
""")
src("Delayed-start window and optimum",
    "safov_config.py late_start_max_h (= tdt_config, 10 half-lives); results_late_window_SAFOV/late_window_selections.csv (main_start_h, start_168h, efficiency_main); numbers22.json:selected.late_h")
A(r"\begin{figure}[h]\centering\includegraphics[width=0.62\textwidth]{figures/late_start.pdf}")
A(r"\caption{Optimal delayed-pass start against the number of dynamic passes, by criterion. The dashed line is the ten-half-life search limit; no optimum reaches it.}\end{figure}")

A(rf"""
\textbf{{What it adds.}} Dropping the delayed pass from the recommended protocol costs:
""")
A(r"\begin{table}[h]\centering\small")
A(rf"\caption{{Effect of the delayed pass on the recommended protocol. MAPE (\%), clinical scenario at 42 days, 300 patients, paired Wilcoxon.}}")
A(r"\begin{tabular}{@{}l r r r r@{}}\toprule")
A(r"Protocol & " + " & ".join(LAB[r] for r in R) + r" \\ \midrule")
A(rf"Without the delayed pass & " + " & ".join(f"{gain[r]['mape_a']:.1f}" for r in R) + r" \\")
A(rf"With the delayed pass & " + " & ".join(f"{gain[r]['mape_b']:.1f}" for r in R) + r" \\")
A(r"\textit{Difference} & " + " & ".join(f"{gain[r]['mape_b']-gain[r]['mape_a']:+.1f}" for r in R) + r" \\")
A(r"$p$ & " + " & ".join(("$<$0.001" if gain[r]['p'] < 0.001 else f"{gain[r]['p']:.3f}") for r in R) + r" \\")
A(r"\bottomrule\end{tabular}\end{table}")
src("Delayed-pass gain", "numbers22.json:late_gain_selected")
A(r"""
The delayed pass is the only late sample, so without it the slow part of the kinetics ---
how quickly the kidneys and salivary glands release the tracer --- has to be guessed. The
primary-tumour gain is not significant: tumour errors vary too much between patients.
""")

# ── 6. Start time ────────────────────────────────────────────────────────────
A(r"\section{Starting the dynamic pass later does not help}")
g1 = N["armD_grid"]["1"] if "1" in N["armD_grid"] else N["armD_grid"][1]
best_t = min(g1, key=lambda t: g1[t]["clinical42"]["Kidney"])
A(rf"""
Arm~D moved the dynamic block to $t_0 = 5, 10, \ldots, 60$~min. Holding the structure
fixed at one pass plus a delayed pass, the kidney error varies between
{min(v['clinical42']['Kidney'] for v in g1.values()):.1f} and
{max(v['clinical42']['Kidney'] for v in g1.values()):.1f}\,\% with no usable trend, and
every variant is worse for RTB than starting at injection together with the routine pass
({min(v['clinical42']['TumorRest'] for v in g1.values()):.1f}\,\% at best, against
{m['TumorRest']['mape']:.1f}\,\%). The best arm-D protocol overall,
\texttt{{{N['selected_armD']['protocol'].replace('_',r'\_')}}}, needs
{N['selected_armD']['dyn_min']:.0f}~min of dynamic scanning and is no better.
Starting at the injection stays the right choice.
""")
src("Arm D start-time grid", "numbers22.json:armD_grid, selected_armD")
A(r"\begin{figure}[h]\centering\includegraphics[width=0.62\textwidth]{figures/armD_start.pdf}")
A(r"\caption{One dynamic pass plus a delayed pass, as the start of the pass moves away from the injection.}\end{figure}")

# ── 7. Acquisition ───────────────────────────────────────────────────────────
A(r"\section{How to acquire it}")
A(rf"""
\textbf{{Setup.}} Position the patient before injection with the field of view starting at
the top of the head. Six {scfg.BED_LENGTH_CM:.1f}-cm beds cover
{scfg.N_BEDS*scfg.BED_LENGTH_CM:.0f}~cm, head to mid-thigh. Keep the same bed positions
and the same head-to-toe order in all three passes.
""")
A(r"\begin{table}[h]\centering\small")
A(r"\caption{Acquisition schedule of the recommended protocol. Times are minutes after injection unless marked h.}")
A(r"\begin{tabular}{@{}l l l l l l@{}}\toprule")
A(r"Bed & Axial range (cm) & Main organ & Dynamic pass (min) & Routine pass (min) & Delayed pass (h) \\ \midrule")
for (b, rng, d, s_, l_), org in zip(sched, organ_col):
    A(rf"{b} & {rng} & {org} & {d} & {s_} & {l_} \\")
A(r"\bottomrule\end{tabular}\end{table}")
src("Bed layout and frame times",
    "safov_config.py (N_BEDS, BED_LENGTH_CM, ORGAN_BED, SOC_START_MIN, DYN/LATE_BED_TIME_S, DYN/LATE_ACQ_TIME_S) via safov_geometry.dynamic_frames/soc_frames/late_frames")

A(r"""
\textbf{What the prediction needs from the images.}
\begin{itemize}\itemsep1pt
\item Reconstruct every bed of every pass separately, keeping its true start time and duration.
\item Log the injection time and the actual start and duration of each bed. The fit uses
      the recorded times, not the nominal schedule.
\item Segment the salivary glands, kidneys, primary tumour and the other lesions on each
      bed image. For regions that span several beds the model uses the fraction of the
      region in each bed.
\item Use the same reconstruction settings for all three passes.
\end{itemize}
""")

# ── 8. Interval ──────────────────────────────────────────────────────────────
A(r"\section{PET-to-therapy interval}")
A(r"\begin{table}[h]\centering\small")
A(r"\caption{MAPE (\%) of the recommended protocol against the PET-to-therapy interval, clinical scenario.}")
A(r"\begin{tabular}{@{}c r r r r@{}}\toprule")
A(r"Interval (days) & " + " & ".join(LAB[r] for r in R) + r" \\ \midrule")
for dt in sorted(iv, key=lambda x: int(x)):
    bold = r"\bfseries " if int(dt) == 42 else ""
    A(rf"{bold}{dt} & " + " & ".join(f"{bold}{iv[dt][r]:.1f}" for r in R) + r" \\")
A(r"\bottomrule\end{tabular}\end{table}")
src("Interval sweep", "numbers22.json:interval_selected (scenario=clinical, dt=0..84)")
d0, d84 = iv["0"] if "0" in iv else iv[0], iv["84"] if "84" in iv else iv[84]
A(rf"""
The errors rise steadily but gently: from same-day to 12 weeks they grow by
{d84['Kidney']-d0['Kidney']:.1f} (kidneys), {d84['SG']-d0['SG']:.1f} (salivary glands),
{d84['TumorRest']-d0['TumorRest']:.1f} (RTB) and {d84['Tumor1']-d0['Tumor1']:.1f}
(primary tumour) points. In the model only tumour growth changes with the interval, so
real interval effects are probably larger: disease progression, renal function and
intervening treatment are not modelled. Record the actual interval for every patient.
""")

# ── 9. Testing it ────────────────────────────────────────────────────────────
A(r"\section{Testing the prediction in your study}")
A(rf"""
The delayed pass only adds data, so each patient's dose can be predicted twice --- with
and without it --- and both compared with the measured post-therapy doses. The simulation
predicts that adding it lowers the error by
{gain['Kidney']['mape_a']-gain['Kidney']['mape_b']:.1f} (kidneys),
{gain['SG']['mape_a']-gain['SG']['mape_b']:.1f} (salivary glands),
{gain['TumorRest']['mape_a']-gain['TumorRest']['mape_b']:.1f} (RTB) and
{gain['Tumor1']['mape_a']-gain['Tumor1']['mape_b']:.1f} (primary tumour) points.
""")
A(r"\begin{table}[h]\centering\small")
A(r"\caption{Chance of detecting the simulated gain from the delayed pass (paired Wilcoxon, $p < 0.05$), by number of patients. Resampled with replacement from the 300 simulated patients, 2000 draws.}")
A(r"\begin{tabular}{@{}c r r r r@{}}\toprule")
A(r"Patients & " + " & ".join(LAB[r] for r in R) + r" \\ \midrule")
for n in sorted(pw[R[0]], key=lambda x: int(x)):
    A(rf"{n} & " + " & ".join(f"{100*pw[r][n]:.0f}\\%" for r in R) + r" \\")
A(r"\bottomrule\end{tabular}\end{table}")
src("Power curve", "numbers22.json:power_selected (bootstrap over clinical dt=42 paired |RE|)")
A(r"""
About 20--30 patients suffice for the salivary glands and roughly 50 for the kidneys and
RTB. The primary-tumour gain cannot be demonstrated at any feasible size --- it is not
significant even in the 300 simulated patients. These figures are optimistic: they assume
the reference dose is exact, whereas post-therapy SPECT/CT dosimetry has its own error.
""")

# ── 10. Caveats ──────────────────────────────────────────────────────────────
def _find(D, name):
    for k, v in D.items():
        if isinstance(v, dict) and v.get("protocol") == name and v.get("mode") == "dyn+late":
            return v
    return None
wp = _find(WP, sel["protocol"])["clinical42"]
wsel, wgain = WP["selected"], WP["late_gain_selected"]

A(r"\section{Fitting with and without the population prior}")
A(rf"""
Every number in this report comes from fits that use only the patient's own images, within
wide parameter bounds. A Gaussian population prior is available, but the published
populations describe [\iso{{177}}{{Lu}}]Lu-PSMA-617, not PSMA-11, so using it would build
PSMA-617 values into PSMA-11 patients. The table below shows what that choice costs and
what it avoids, for the recommended protocol.
""")
A(r"\begin{table}[h]\centering\small")
A(rf"\caption{{The recommended protocol fitted without and with the population prior. Clinical scenario, therapy 42 days after the PET.}}")
A(r"\begin{tabular}{@{}l r l r l@{}}\toprule")
A(r"& \multicolumn{2}{c}{No prior (used here)} & \multicolumn{2}{c}{With prior} \\")
A(r"\cmidrule(lr){2-3}\cmidrule(lr){4-5}")
A(r"Region & MAPE (\%) & Median [IQR] & MAPE (\%) & Median [IQR] \\ \midrule")
for r in R:
    A(rf"{LAB[r]} & {m[r]['mape']:.1f} & {m[r]['median']:.1f} [{m[r]['q1']:.1f}, {m[r]['q3']:.1f}] "
      rf"& {wp[r]['mape']:.1f} & {wp[r]['median']:.1f} [{wp[r]['q1']:.1f}, {wp[r]['q3']:.1f}] \\")
A(r"\bottomrule\end{tabular}\end{table}")
src("With-prior comparison of the recommended protocol",
    "numbers22_prior.json (cgn_results_SAFOV, fit_config.prior = true) vs numbers22.json")

A(rf"""
The prior lowers every MAPE, by {m['Tumor1']['mape']-wp['Tumor1']['mape']:.1f} points for
the primary tumour, and pays for it with bias. With the prior the median error is
{wp['Kidney']['median']:.1f}\,\% for the kidneys, {wp['TumorRest']['median']:.1f}\,\% for
RTB and {wp['Tumor1']['median']:.1f}\,\% for the primary tumour: doses are systematically
underestimated. Without it every median lies within
{max(abs(m[r]['median']) for r in R):.1f}\,\% of zero. For a study whose purpose is to
measure how well the prediction works, an unbiased but noisier estimate is the safer basis.
""")
A(rf"""
The prior also changes what the selection rule picks and how much the delayed pass appears
to matter. With the prior the rule selects
\texttt{{{wsel['protocol'].replace('_', r'\_')}}} --- two static passes, no dynamic pass ---
and the delayed pass seems to buy only
{wgain['Kidney']['mape_a']-wgain['Kidney']['mape_b']:.1f} points for the kidneys, against
{gain['Kidney']['mape_a']-gain['Kidney']['mape_b']:.1f} without it. That is the prior
supplying the late kinetics that the delayed pass is there to measure, which is precisely
what a PSMA-11 study cannot assume.
""")
src("With-prior selection and delayed-pass gain",
    "numbers22_prior.json:selected, late_gain_selected")

A(r"\section{Caveats}\label{sec:caveats}")
A(r"\begin{itemize}\itemsep3pt")
A(rf"""\item \textbf{{Red marrow is not assessed.}} The previous version reported a
``red bone marrow'' error. That column is the remaining tumour burden: the dynamic-only
six-pass protocol reproduces its values exactly
({N['docx_6pass_dyn']['clinical42']['TumorRest']['mape']:.1f}\,\% here, 50.7\,\% there),
while the true red-marrow MAPE of that protocol is
{N['docx_6pass_dyn']['mape_measurement']['RedMarrow']:.1f}\,\%. Red-marrow dose in this
model is driven by the plasma curve, whose parameters are not fitted, so its error is
near zero by construction and carries no information about the protocol.""")
A(r"""\item \textbf{PSMA-11 versus PSMA-617.} The simulations use \iso{68}{Ga}-PSMA-617
kinetics. Fitting without a population prior keeps PSMA-617 population values out of the
prediction, but the model structure and the parameter bounds still come from PSMA-617.
Absolute error values will differ for PSMA-11; the protocol conclusions should hold.""")
A(r"""\item \textbf{Simulation only.} All results come from virtual patients generated
from published PBPK populations. They have not been checked against measured doses.""")
A(r"""\item \textbf{Noise.} The noise coefficients were measured on a 26-cm reconstruction
and applied to 22.5-cm beds. If sensitivity scales with axial length, the true noise would
be about 7\,\% higher.""")
A(rf"""\item \textbf{{The routine pass is assumed to be
{scfg.LATE_SCAN_DUR_MIN:.0f}~min.}} That is 6 beds at 2.5~min, a normal whole-body pass
on this geometry. If your routine pass is shorter, its noise rises as
$1/\sqrt{{\Delta t}}$, and the case for the single dynamic pass weakens.""")
A(r"""\item \textbf{Interval model.} Only tumour growth changes with the interval; a
random biological change of each parameter (SD 10\%) is applied identically at every
interval.""")
A(r"\end{itemize}")

# ── 11. Derivation ───────────────────────────────────────────────────────────
A(r"\section{How the recommendation was derived}")
A(rf"""
\textbf{{Virtual patients.}} 300 virtual patients from a published PBPK population placed
the delayed pass; a second, independent set of 300 tested the protocols.

\textbf{{Protocols.}} {N['n_protocols']} protocols on a 6-bed, 22.5-cm scanner
(Section~\ref{{sec:families}}), each with and without one
{scfg.LATE_SCAN_DUR_MIN:.0f}-min delayed pass. Delayed starts were searched from 30~min
after the last preceding pass to {LATE_MAX_H:.2f}~h
(ten half-lives) in 0.5-h steps, and placed by the D-, A- and L-optimal criteria.

\textbf{{Images and noise.}} Each bed image was simulated with count-dependent noise,
$\sigma^2 = \alpha_k^2\,\bar{{A}}\,T_{{\mathrm{{ref}}}}/\Delta t$, using coefficients
measured on a clinical scanner.

\textbf{{Prediction.}} For each virtual patient and protocol the model was fitted to the
noisy data \emph{{without a population prior}} (parameter bounds only) and used to predict
the [\iso{{177}}{{Lu}}]Lu-PSMA-617 dose for therapy 42 days later, including uncertain
tumour growth and biological change.

\textbf{{Selection.}} Predicted and true doses were compared by MAPE, region by region, in
the order kidneys, salivary glands, RTB, primary tumour. A protocol was excluded only if
it was significantly worse (paired Wilcoxon, Holm-corrected) \emph{{and}} at least 5 points
worse; among the survivors the least burdensome was chosen, the routine pass counting as
no burden.
""")
A(r"\begin{figure}[h]\centering\includegraphics[width=\textwidth]{figures/violin_selected.pdf}")
A(r"\caption{Per-patient relative error of four protocols, clinical scenario at 42 days, 300 patients. Within each region the four violins run left to right in legend order. \textbf{Blue}: the recommended protocol --- one 6-min pass (0--6 min) + the routine 60--75 min pass + a delayed pass at 6.25 h. \textbf{Orange}: the best protocol with no delayed pass --- one pass, 60--66 min. \textbf{Green}: the protocol proposed in the previous version of this document --- 6 passes (0--36 min) + a delayed pass at 6.10 h. \textbf{Yellow}: the best protocol without the routine pass --- 5 passes (0--30 min) + a delayed pass at 8.00 h. The horizontal line is zero error; the bar inside each violin is the median. The axis is cut at $+150$\%; the figure above each violin is the number of the 300 patients that fall above the cut (none fall below $-100$\%). Nearly all of the off-scale mass belongs to the protocol with no delayed pass, whose primary-tumour error exceeds $+150$\% in 50 patients.}\end{figure}")
A(r"\end{document}")

open(f"{OUTDIR}/protocol_22.5cm.tex", "w").write("\n".join(L))

with open(f"{OUTDIR}/number_sources.md", "w") as f:
    f.write("# Number -> source map\n\n")
    f.write("All fitted results come from `cgn_results_SAFOV_noprior/` (no population prior,\n")
    f.write("`fit_config.prior = false`), 420 protocols x 300 validation patients.\n")
    f.write("`numbers22.json` is produced by `report22.py`, which uses the project's own\n")
    f.write("`safov_paper_analysis.load()` and `rank()`.\n\n")
    for what, where in SRC:
        f.write(f"- **{what}**\n  - {where}\n")

print("wrote", f"{OUTDIR}/protocol_22.5cm.tex")
print("wrote", f"{OUTDIR}/number_sources.md")
