#!/usr/bin/env python3
"""Slides (beamer PDF) collecting the HPS refit-chain monitoring plots: ACTS vs Java KF.

Runs the full plot set (hps/monitoring_io.makeAllPlots: separate PDF+PNG per plot,
iterative-Gaussian core fits, ACTS superimposed on Java, Java/ACTS ratio bottom panels)
and builds a beamer deck embedding the PDFs: two plots per slide for the pulls and
the parameter residuals (q/p alone), one per slide for the rest, plus a table of the
relevant differences between the two fitters.

One input = a single deck (plots flat in the output dir, the historical behaviour).
Two inputs (--input truth-chain ROOT, --input-java java-chain ROOT) = a deck in TWO
parts, making the chain behind every plot explicit (plots in part1/ and part2/):

    Part I   truth proto tracks: hits = the truth-matched clusters of each MC particle,
             seed = smeared truth at the beam-spot perigee. The two fitters see
             DIFFERENT hit content (Java's pat-rec share + dropped hits) - the
             fitter comparison includes the hit-content difference.
    Part II  hps-java track refits: hits = EXACTLY the KalmanFullTracks clusters,
             seed = the Java track's own AtPerigee state. Identical hit content by
             construction - the ACTS-Java differences are pure fitter differences.

Usage (from the hps-acts root):
    python3 tools/plots/hps/make_slides.py -i truth_chain.root -o ./hps_monitoring_plots
    python3 tools/plots/hps/make_slides.py -i truth_chain.root --input-java java_chain.root \
        -o ./hps_monitoring_plots
    # -> hps_monitoring_plots/hps_monitoring_slides.pdf (and the per-plot PDFs)
"""

import argparse
import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from hps import hpsConfiguration as hcfg
from hps import monitoring_io as mio

TEX_NAME = "hps_monitoring_slides.tex"

# plots sharing one slide (two per slide; everything else one per slide)
PAIRED = [
    ("pull_d0", "pull_z0"),
    ("pull_phi", "pull_theta"),
    ("res_param_d0", "res_param_z0"),
    ("res_param_phi", "res_param_theta"),
]
_PAIR_LOOKUP = {a: b for a, b in PAIRED} | {b: a for a, b in PAIRED}


def _texify(s):
    """ROOT marker (#phi, #chi^{2}, ...) -> LaTeX for the beamer frame titles."""
    for a, b in [("#chi^{2}", r"$\chi^{2}$"), ("#phi", r"$\phi$"), ("#theta", r"$\theta$"),
                 ("#mu", r"$\mu$"), ("#sigma", r"$\sigma$"), ("#minus", "$-$"),
                 ("#approx", r"$\approx$"), ("d_{0}", "$d_{0}$"), ("z_{0}", "$z_{0}$"),
                 ("ndf_{eff}", "ndf$_{eff}$"), ("_{eff}", "$_{eff}$")]:
        s = s.replace(a, b)
    return s


def _sub(results, names):
    """The framesubtitle numbers for one or two plots."""
    sub = []
    for n in names:
        for lbl, s in results[n]["summary"].items():
            if "rms" not in s:
                sub.append("%s: %d points" % (lbl, s.get("points", 0)))
                continue
            entry = "%s: rms=%.3f" % (lbl, s["rms"])
            if "fitNdf" in s:
                entry += r", $\chi^{2}$ fit ndf$_{eff}$=%.1f" % s["fitNdf"]
            elif "fitSigma" in s:
                entry += ", core $\\mu$=%+.3f, $\\sigma$=%.3f" % (s["fitMu"], s["fitSigma"])
            sub.append("%s (%s)" % (entry, n.replace("_", r"\_")))
    return " \\quad ".join(sub)


def _chi2Frame(results, prefix=""):
    """The chi2/ndf slide: fit numbers as text on the left half, plot on the right."""
    summ = results["chi2ndf"]["summary"]

    def block(lbl):
        e = summ[lbl]
        line = "%s: rms = %.3f" % (lbl, e["rms"])
        if "fitNdf" in e:
            line += ", $\\\\chi^{2}$-fit ndf$_{eff}$ = %.1f" % e["fitNdf"]
        return line

    a, j = block("ACTS KF"), block("Java KF")
    return "\n".join([
        r"\begin{frame}[fragile]{%s}" % _texify(hcfg.captions["chi2ndf"]),
        r"\centering",
        r"\begin{columns}[c]",
        r"\column{0.42\textwidth}\centering",
        r"\vspace{0.6cm}",
        r"\begin{itemize}\small",
        r"\item " + a,
        r"\item " + j,
        r"\item the tracks are a mixture of ndf values: ndf$_{eff}$ is an effective summary",
        r"\item the $\chi^{2}(n)/n$ pdf has mean 1; the fit finds the best single-$n$ compromise",
        r"\item per-NHits slices on the next slides",
        r"\end{itemize}",
        r"\column{0.56\textwidth}\centering",
        r"\includegraphics[height=0.85\textheight]{%schi2ndf.pdf}" % prefix,
        r"\end{columns}",
        r"\end{frame}",
    ])


def _singleFrame(name, results, prefix=""):
    return "\n".join([
        r"\begin{frame}[fragile]{%s}" % _texify(hcfg.captions.get(name, name.replace("_", r"\_"))),
        r"\framesubtitle{%s}" % _sub(results, [name]),
        r"\vspace{0.1cm}",
        r"\centering",
        r"\includegraphics[height=0.82\textheight]{%s%s.pdf}" % (prefix, name),
        r"\end{frame}",
    ])


def _pairFrame(a, b, results, prefix=""):
    def title(n):
        return _texify(hcfg.captions.get(n, n.replace("_", r"\_")))
    return "\n".join([
        r"\begin{frame}[fragile]{%s \hspace{0.4cm}|\hspace{0.4cm} %s}" % (title(a), title(b)),
        r"\framesubtitle{%s}" % _sub(results, [a, b]),
        r"\centering",
        r"\begin{columns}[c]",
        r"\column{0.5\textwidth}\centering",
        r"\includegraphics[width=0.98\textwidth]{%s%s.pdf}" % (prefix, a),
        r"\column{0.5\textwidth}\centering",
        r"\includegraphics[width=0.98\textwidth]{%s%s.pdf}" % (prefix, b),
        r"\end{columns}",
        r"\end{frame}",
    ])


def _partFrame(title, bullets):
    """A part divider: which chain produced the plots that follow."""
    tex = [r"\begin{frame}{%s}" % title, r"\begin{itemize}\large"]
    tex += [r"\item %s" % b for b in bullets]
    tex += [r"\end{itemize}", r"\end{frame}"]
    return "\n".join(tex)


_PART_I = _partFrame(
    "Part I: truth proto tracks",
    [r"hits: the truth-matched strip clusters of each MC particle",
     r"seed: smeared truth at the beam-spot perigee",
     r"the two fitters see \textbf{different} hit content: Java's tracks come from its own "
     r"pattern recognition and drop hits - the ACTS-Java differences below mix the hit "
     r"content into the fitter comparison",
     r"4647 ACTS tracks vs 4430 Java tracks (Java misses 217 short truth tracks)"])

_PART_II = _partFrame(
    "Part II: hps-java track refits (the tracks Java actually produces)",
    [r"hits: \textbf{exactly} the \texttt{KalmanFullTracks} clusters (nHits = ndf$+$5, "
     r"53611 track hits on this file)",
     r"seed: the Java track's own \texttt{AtPerigee} state (covariance $\times 10^{2}$)",
     r"identical hit content by construction: the remaining ACTS-Java differences are "
     r"\textbf{pure fitter differences}",
     r"the two fitters converge: ACTS-Java rms d0 0.062 mm, $\phi$ 5.6e$-$4, q/p 0.011 GeV$^{-1}$ "
     r"(vs 0.39 mm / 4.1e$-$3 / 0.099 in Part I)"])

_FITTER_TABLE = r"""
\begin{frame}{The two fitters: relevant differences}
  {\scriptsize
  \setlength{\tabcolsep}{3pt}
  \begin{tabular}{p{2.4cm} p{5.5cm} p{6.2cm}}
    \textbf{Aspect} & \textbf{ACTS KF (this chain)} & \textbf{Java KF (\texttt{KalmanFullTracks})} \\ \hline
    Measurements &
      the cluster collection of the LCIO file, as 1D bound \texttt{loc0} on the exported
      sensor surface with the cluster covariance from the file. Part I: the
      truth-matched clusters of each particle; Part II: exactly the Java track's own
      clusters - identical to the Java fit's input only there &
      its own pattern recognition: a subset of the same cluster collection (Part I:
      different from the ACTS input; Part II: identical by construction); hit errors
      from the same cluster covariance \\ \hline
    Start state &
      Part I: truth-smeared at the beam-spot perigee; Part II: the Java track's own
      \texttt{AtPerigee} state (\texttt{HpsTrackParams} conversion with the stored
      \texttt{bLocal}, covariance $\times$ inflation$^{2}$) &
      its own pattern recognition (\texttt{KalmanPatRec}) and Kalman full fit \\ \hline
    Material &
      silicon-only, exporter sensor slabs; no Kapton/CF/support (sim has $+12\%$ budget) &
      silicon-only, \texttt{SiStripPlane} per sensor; same gaps \\ \hline
    Propagation &
      EigenStepper RK4 in the exported field map (map vs lcsim: $5.6\cdot10^{-10}$\,T);
      free-to-bound correction OFF &
      RK through the same map; propagators cross-validated against each other's
      smoothed states (hps-acts propagation tests) \\ \hline
    MS / E-loss &
      multiple scattering ON, energy loss OFF &
      multiple scattering ON, energy loss OFF \\ \hline
    Hit acceptance &
      ALL input hits enter the fit: no outlier rejection ($\chi^{2}$ cut $=$ inf;
      nOutliers $=$ 0 on every track; ndf = nHits$-$5, includes thick-sensor
      delta-cluster tails). Part I: every truth-matched cluster (typical 13--14);
      Part II: exactly Java's hits, none dropped &
      its own pattern recognition, then fit-quality-driven hit dropping
      (\texttt{KalTrack.removeHit}): on Part-I matched tracks mean 12.10 hits vs the
      truth-matched 12.20 \\ \hline
    $\chi^{2}$ behaviour &
      Part I: mean 1.63 / median 1.06; Part II: mean 1.28 / median 0.96 &
      mean 1.94 / median 1.36 (the same tracks in both parts) \\ \hline
    Output state &
      perigee at the beam spot (reference surface) &
      \texttt{AtPerigee} pivot = the same beam spot; $\omega$ uses stored \texttt{bLocal};
      conversion via \texttt{HpsTrackParams} \\ \hline
    Truth reference &
      exact truth at the same perigee (\texttt{truthParametersAtPerigee}) &
      same, converted to the Java convention for comparison \\ \hline
  \end{tabular}}
\end{frame}
"""

_INTRO = r"""
\begin{frame}{Sample and chains}
  \begin{itemize}
  \item single-$\mu$ MC, 4816 events, run 14272, \texttt{HPS\_Run2021Pass1\_v10-dev\_14272};
    Java reference: \texttt{KalmanFullTracks}
  \item \textbf{Part I: truth proto tracks} $\rightarrow$ stock ACTS Kalman fitter (MS on,
    silicon-only material), beam-spot perigee - the fitter/geometry/convention validation
    on truth-matched hits
  \item \textbf{Part II: hps-java track refits} - the tracks Java actually produces, with
    exactly Java's hit content, seeded from the track's own AtPerigee state: the same plot
    set on identical inputs
  \item black circles: ACTS KF; open circles: Java KF; curves: iterative-Gaussian core fits;
    bottom panels: Java/ACTS ratio
  \item truth track parameters exist at the perigee only, so last-hit pulls are the
    measurement pulls of each track's last hit
  \item the $\theta$ pull excess (rms 1.4) is in the non-Gaussian tails: core
    $\sigma\approx 1.0$ for both fitters (HPS/pulls\_acts\_java.md), in both parts
  \end{itemize}
\end{frame}
"""


def _plotFrames(results, prefix):
    """The plot frames of one part, in plotOrder."""
    frames = []
    done = set()
    for name in hcfg.plotOrder:
        if name not in results or name in done:
            continue
        if name == "chi2ndf":
            frames.append(_chi2Frame(results, prefix))
            done.add(name)
            continue
        partner = _PAIR_LOOKUP.get(name)
        if partner and partner in results:
            frames.append(_pairFrame(name, partner, results, prefix))
            done.update([name, partner])
        else:
            frames.append(_singleFrame(name, results, prefix))
            done.add(name)
    return frames


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", "-i", required=True,
                    help="truth-chain hps_refit_monitoring.root (Part I)")
    ap.add_argument("--input-java", "-j", default=None,
                    help="java-chain hps_refit_monitoring.root (Part II: refits of the "
                         "hps-java tracks with exactly their hit content). Without it the "
                         "deck has a single part (the historical behaviour).")
    ap.add_argument("--output-dir", "-o", default="./hps_monitoring_plots",
                    help="plots AND slides go here")
    ap.add_argument("--title", default="HPS ACTS refit chain: ACTS vs Java KF")
    args = ap.parse_args()

    if not os.path.exists(args.input):
        print("HPSACTS_SKIP %s does not exist" % args.input)
        return 0
    two_parts = args.input_java is not None
    if two_parts and not os.path.exists(args.input_java):
        print("HPSACTS_SKIP %s does not exist" % args.input_java)
        return 0

    # 1. all plots (separate PDFs, fits, ratio panels, ACTS superimposed on Java)
    if two_parts:
        part1 = os.path.join(args.output_dir, "part1")
        part2 = os.path.join(args.output_dir, "part2")
        results1 = mio.makeAllPlots(args.input, part1)
        results2 = mio.makeAllPlots(args.input_java, part2)
        if not results1 or not results2:
            print("no plots produced")
            return 1
        n_plots = len(results1) + len(results2)
    else:
        results1 = mio.makeAllPlots(args.input, args.output_dir)
        if not results1:
            print("no plots produced")
            return 1
        n_plots = len(results1)

    # 2. the beamer deck
    tex = [
        r"\documentclass[aspectratio=169]{beamer}",
        r"\usepackage{graphicx}",
        r"\usepackage{lmodern}",
        r"\usetheme{default}",
        r"\setbeamertemplate{navigation symbols}{}",
        r"\setbeamertemplate{footline}[frame number]{}",
        r"\title{%s}" % args.title,
        r"\subtitle{hps-acts refit chain, HpsFitComparisonWriter monitoring}",
        r"\date{\today}",
        r"\begin{document}",
        r"\begin{frame}",
        r"\titlepage",
        r"\end{frame}",
        _INTRO,
        _FITTER_TABLE,
    ]

    if two_parts:
        tex.append(_PART_I)
        tex += _plotFrames(results1, "part1/")
        tex.append(_PART_II)
        tex += _plotFrames(results2, "part2/")
    else:
        tex += _plotFrames(results1, "")
    tex.append(r"\end{document}")

    texPath = os.path.join(args.output_dir, TEX_NAME)
    with open(texPath, "w") as f:
        f.write("\n".join(tex) + "\n")

    # 3. compile (twice for the layout)
    for _ in range(2):
        subprocess.run(["pdflatex", "-interaction=nonstopmode", TEX_NAME],
                       cwd=args.output_dir, stdout=subprocess.DEVNULL,
                       stderr=subprocess.DEVNULL)

    pdf = os.path.join(args.output_dir, TEX_NAME.replace(".tex", ".pdf"))
    if not os.path.exists(pdf):
        print("pdflatex failed; %s left for manual compilation" % texPath)
        return 1
    print("HPS SLIDES DONE: %s (%d plots)" % (pdf, n_plots))
    return 0


if __name__ == "__main__":
    sys.exit(main())
