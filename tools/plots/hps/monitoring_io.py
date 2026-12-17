# Shared histogram building and canvas drawing for the HPS refit-chain monitoring,
# on top of the indetmplib plotting conventions (common/io.py, common/alignmentUtils.py).

import os

import ROOT as r

from common.alignmentUtils import MakeFit
from common.io import doLegend

from hps import hpsConfiguration as hcfg

r.gStyle.SetOptStat(0)


def fitChi2Ndf(h, color, ndfStart=6.0, xmax=8.0):
    """One-parameter chi-square fit of a chi2/ndf distribution: the pdf of
    chi2(n)/n with the effective ndf n free (NOT a Gaussian)."""
    import math
    f = r.TF1("chi2ndf_fit",
              "[0]*TMath::Power([1]/2,[1]/2)/TMath::Gamma([1]/2)"
              "*TMath::Power(x,[1]/2-1)*TMath::Exp(-[1]*x/2)",
              1e-4, xmax)
    f.SetParameter(0, h.GetMaximum())
    f.SetParameter(1, ndfStart)
    f.SetParLimits(1, 0.5, 100.0)
    h.Fit(f, "RQN")
    f.SetLineColor(color)
    return f


def _histo(rdf, expr, sel, name, xtitle, bins):
    """One normalised TH1 from an RDataFrame; returns None when the column/selection is empty.

    The expression is always routed through Define: array elements like "pullsActs[3]"
    are valid Define expressions but not valid Histo1D column names in PyROOT."""
    try:
        rdf1 = rdf.Filter(sel) if sel else rdf
        col = name + "_v"
        rdf1 = rdf1.Define(col, expr)
        h = rdf1.Histo1D((name, "", bins[0], bins[1], bins[2]), col)
        h = h.GetValue()
    except Exception as e:
        print("    (skipped %s: %s)" % (name, str(e).split("\n")[0]))
        return None
    h.SetDirectory(0)
    h.SetName(name)
    h.GetXaxis().SetTitle(xtitle)
    if h.GetEntries() < 1 or h.Integral() <= 0.:
        return None
    h.Scale(1.0 / h.Integral())
    return h


def _histoFromNumpy(values, name, xtitle, bins):
    h = r.TH1F(name, name, bins[0], bins[1], bins[2])
    h.SetDirectory(0)
    for v in values:
        h.Fill(v)
    h.GetXaxis().SetTitle(xtitle)
    if h.GetEntries() < 1 or h.Integral() <= 0.:
        return None
    h.Scale(1.0 / h.Integral())
    return h


def buildLastHitHistograms(fileName):
    """Histograms of each track's LAST hit (hits tree rows are monotonic in trackGlobal
    and filled in measurement order, i.e. sorted along the beam).

    Returns {"lasthit_u_pull": {"acts": TH1}, "lasthit_u_residual": {"acts": ..., "java": ...}}.
    Truth track parameters exist only at the perigee, so this is the per-hit measurement
    pull/residual, not a parameter pull vs truth.
    """
    import numpy as np
    import uproot

    f = uproot.open(fileName)
    if "hits" not in f:
        return {}
    hits = f["hits"].arrays(["trackGlobal", "pullActs", "resActs", "resJava", "hasJavaState"],
                            library="np")
    tg = np.asarray(hits["trackGlobal"])
    if not np.all(np.diff(tg) >= 0):
        raise RuntimeError("hits tree is not monotonic in trackGlobal; last-hit selection unsafe")
    ends = np.flatnonzero(np.diff(tg)) + 1
    last = np.zeros(len(tg), dtype=bool)
    last[ends] = True
    last[-1] = True

    out = {}
    c = hcfg.config["lasthit_u_pull"]
    h = _histoFromNumpy(np.asarray(hits["pullActs"])[last], "lasthit_u_pull_acts",
                        c["xtitle"], c["bins"])
    if h is not None:
        out["lasthit_u_pull"] = {"acts": h}

    c = hcfg.config["lasthit_u_residual"]
    pair = {}
    h = _histoFromNumpy(np.asarray(hits["resActs"])[last], "lasthit_u_residual_acts",
                       c["xtitle"], c["bins"])
    if h is not None:
        pair["acts"] = h
    sel = last & (np.asarray(hits["hasJavaState"]) == 1)
    h = _histoFromNumpy(np.asarray(hits["resJava"])[sel], "lasthit_u_residual_java",
                       c["xtitle"], c["bins"])
    if h is not None:
        pair["java"] = h
    if pair:
        out["lasthit_u_residual"] = pair
    return out


_SPECIALS = {"lasthit": buildLastHitHistograms}

def buildChi2VsNhitsGraphs(fileName, minTracksPerBin=25):
    """chi2/ndf in bins of NHits: one point per sufficiently populated NHits bin.

    Returns {"chi2ndf_mean_vs_nhits": {"acts": TGraphErrors, "java": ...},
             "chi2ndf_ndfeff_vs_nhits": {...}}. The Java series uses its own
    hits-on-track (javaNdf + 5) as the x value. ndf_eff comes from a chi2(n)/n
    fit of the bin's chi2/ndf distribution (fitChi2Ndf).
    """
    import numpy as np
    import uproot

    f = uproot.open(fileName)
    if "tracks" not in f:
        return {}
    tr = f["tracks"].arrays(["nHits", "actsChi2", "actsNdf", "javaChi2", "javaNdf"],
                            library="np")
    nhA = np.asarray(tr["nHits"])
    ndfA = np.asarray(tr["actsNdf"])
    maskA = ndfA > 0
    chiA = np.asarray(tr["actsChi2"]) / np.where(maskA, ndfA, 1)
    nhJ = np.asarray(tr["javaNdf"]) + 5
    ndfJ = np.asarray(tr["javaNdf"])
    maskJ = ndfJ > 0
    chiJ = np.asarray(tr["javaChi2"]) / np.where(maskJ, ndfJ, 1)

    def meanGraph(mask, x, vals, tag, minPerBin=None):
        minPerBin = minTracksPerBin if minPerBin is None else minPerBin
        gx, gy, ge = [], [], []
        if not mask.any():
            return None
        for nh in np.unique(x[mask]):
            sel = mask & (x == nh)
            n = int(sel.sum())
            if n < minPerBin:
                continue
            gx.append(float(nh))
            gy.append(float(np.mean(vals[sel])))
            ge.append(float(np.std(vals[sel]) / np.sqrt(n)))
        if not gx:
            return None
        g = r.TGraphErrors(len(gx), np.array(gx), np.array(gy),
                           np.zeros(len(gx)), np.array(ge))
        g.SetName(tag)
        return g

    def ndfEffGraph(mask, x, vals, tag, minPerBin=None, xmax=8.0):
        minPerBin = minTracksPerBin if minPerBin is None else minPerBin
        gx, gy, ge = [], [], []
        if not mask.any():
            return None
        for nh in np.unique(x[mask]):
            v = vals[mask & (x == nh)]
            if len(v) < minPerBin:
                continue
            h = r.TH1F(tag + str(int(nh)), "", 60, 0.0, xmax)
            for t in v:
                h.Fill(t)
            fit = fitChi2Ndf(h, r.kBlack, xmax=xmax)
            gx.append(float(nh))
            gy.append(fit.GetParameter(1))
            ge.append(fit.GetParError(1))
        if not gx:
            return None
        g = r.TGraphErrors(len(gx), np.array(gx), np.array(gy),
                           np.zeros(len(gx)), np.array(ge))
        g.SetName(tag)
        return g

    TRUNC = 4.0  # truncated chi2/ndf < 4 series (user request)

    out = {}
    mean = {}
    g = meanGraph(maskA, nhA, chiA, "chi2ndf_mean_acts")
    if g is not None:
        mean["acts"] = g
    g = meanGraph(maskJ, nhJ, chiJ, "chi2ndf_mean_java")
    if g is not None:
        mean["java"] = g
    g = meanGraph(maskA & (chiA < TRUNC), nhA, chiA, "chi2ndf_mean_acts_trunc", 10)
    if g is not None:
        mean["acts_trunc"] = g
    g = meanGraph(maskJ & (chiJ < TRUNC), nhJ, chiJ, "chi2ndf_mean_java_trunc", 10)
    if g is not None:
        mean["java_trunc"] = g
    if mean:
        out["chi2ndf_mean_vs_nhits"] = mean

    eff = {}
    g = ndfEffGraph(maskA, nhA, chiA, "chi2ndf_eff_acts")
    if g is not None:
        eff["acts"] = g
    g = ndfEffGraph(maskJ, nhJ, chiJ, "chi2ndf_eff_java")
    if g is not None:
        eff["java"] = g
    g = ndfEffGraph(maskA & (chiA < TRUNC), nhA, chiA, "chi2ndf_eff_acts_trunc", 10, xmax=TRUNC)
    if g is not None:
        eff["acts_trunc"] = g
    g = ndfEffGraph(maskJ & (chiJ < TRUNC), nhJ, chiJ, "chi2ndf_eff_java_trunc", 10, xmax=TRUNC)
    if g is not None:
        eff["java_trunc"] = g
    if eff:
        out["chi2ndf_ndfeff_vs_nhits"] = eff
    return out


def plotGraphOverlay(name, graphs, legends, outdir, xtitle, ytitle,
                     xlim=(5.5, 15.5), ylim=(0.0, 3.0), refLineNdf=False, legLoc=1):
    """Canvas with TGraphErrors overlaid (ACTS superimposed on Java), optionally
    with the nominal ndf = NHits - 5 reference line."""
    c = r.TCanvas(name, name, 800, 800)
    c.SetTicks(1, 1)
    c.SetLeftMargin(0.16)
    c.SetRightMargin(0.05)
    c.SetTopMargin(0.09)
    c.SetBottomMargin(0.16)
    frame = c.DrawFrame(xlim[0], ylim[0], xlim[1], ylim[1])
    frame.GetXaxis().SetTitle(xtitle)
    frame.GetYaxis().SetTitle(ytitle)
    frame.GetXaxis().SetTitleSize(0.05)
    frame.GetXaxis().SetTitleOffset(1.15)
    frame.GetYaxis().SetTitleSize(0.05)
    frame.GetYaxis().SetTitleOffset(1.45)
    if refLineNdf:
        line = r.TLine(xlim[0], xlim[0] - 5, xlim[1], xlim[1] - 5)
        line.SetLineStyle(r.kDashed)
        line.SetLineColor(r.kGray + 2)
        line.SetLineWidth(2)
        line.Draw("same")
    drawn, summary = [], {}
    for i, lbl in enumerate(legends):
        key = lbl if lbl in graphs else {"ACTS KF": "acts", "Java KF": "java"}[lbl]
        g = graphs[key]
        g.SetMarkerStyle(hcfg.markers[i % len(hcfg.markers)])
        g.SetMarkerColor(hcfg.colors[i % len(hcfg.colors)])
        g.SetLineColor(hcfg.colors[i % len(hcfg.colors)])
        g.SetLineWidth(2)
        g.Draw("P same")
        drawn.append(g)
        summary[lbl] = {"points": int(g.GetN())}
    leg = doLegend(drawn, list(legends), legLoc)
    if leg:
        leg.Draw()
    text = r.TLatex()
    text.SetNDC()
    text.SetTextFont(42)
    text.SetTextSize(0.04)
    text.DrawLatex(0.16, 0.92, hcfg.HpsText)
    os.makedirs(outdir, exist_ok=True)
    c.SaveAs(os.path.join(outdir, name + hcfg.oFext))
    c.SaveAs(os.path.join(outdir, name + ".pdf"))
    return summary




def buildHistograms(fileName, which="acts"):
    """All monitoring histos of one series from one monitoring ROOT file.

    which = "acts" (the ACTS Kalman refit) or "java" (the hps-java KalmanFullTracks).
    Returns {configName: TH1} in hcfg.plotOrder order.
    """
    out, specials = {}, {}
    f = r.TFile(fileName)
    if not f or f.IsZombie():
        raise IOError("cannot open " + fileName)
    trees = set(k.GetName() for k in f.GetListOfKeys())
    f.Close()
    for name in hcfg.plotOrder:
        cfg = hcfg.config[name]
        if "specialGraph" in cfg:
            continue  # handled by makeAllPlots directly (graph plots)
        if "special" in cfg:
            if cfg["special"] not in specials:
                try:
                    specials[cfg["special"]] = _SPECIALS[cfg["special"]](fileName)
                except Exception as e:
                    print("    (skipped %s: %s)" % (cfg["special"], str(e).split("\n")[0]))
                    specials[cfg["special"]] = {}
            h = specials[cfg["special"]].get(name, {}).get(which)
            if h is not None:
                out[name] = h
            continue
        if cfg["tree"] not in trees:
            print("    (skipped %s: no tree %s in %s)" % (name, cfg["tree"], fileName))
            continue
        rdf = r.RDataFrame(cfg["tree"], fileName)
        expr = cfg["acts"] if which == "acts" else cfg["java"]
        sel = cfg["actsSel"] if which == "acts" else cfg["javaSel"]
        if not expr:
            continue
        h = _histo(rdf, expr, sel, "%s_%s" % (name, which), cfg["xtitle"], cfg["bins"])
        if h is not None:
            out[name] = h
    return out


def _ratioGraph(hRef, hCmp):
    """TGraphAsymmErrors of hCmp/hRef per bin (Java/ACTS), for the ratio bottom panel."""
    n = 0
    xs, ys, ylo, yhi = [], [], [], []
    for b in range(1, hRef.GetNbinsX() + 1):
        c1, c2 = hRef.GetBinContent(b), hCmp.GetBinContent(b)
        if c1 <= 0. or c2 <= 0.:
            continue
        e1, e2 = hRef.GetBinError(b), hCmp.GetBinError(b)
        x = hRef.GetBinCenter(b)
        dx = hRef.GetBinWidth(b) / 2.0
        rat = c2 / c1
        err = abs(rat) * ((e1 / c1) ** 2 + (e2 / c2) ** 2) ** 0.5
        xs += [x - dx, x + dx]
        ys += [rat, rat]
        ylo += [err, err]
        yhi += [err, err]
        n += 1
    if n == 0:
        return None, None
    import numpy as np
    exlo = np.zeros(2 * n)
    g = r.TGraphAsymmErrors(n, np.array(xs[:2 * n:2]), np.array(ys[::2]),
                            exlo, exlo, np.array(ylo[::2]), np.array(yhi[::2]))
    g.SetName(hCmp.GetName() + "_ratio")
    return g, (min(ys) - 0.3 * max(abs(1 - min(ys)), 0.1), max(ys) + 0.3 * max(abs(1 - max(ys)), 0.1))


def plotOverlay(name, histos, legends, outdir, logY=False, sigmaRange=2.0, dofit=True,
                fitType="gaus", legLoc=4, ratioRange=None):
    """One canvas: overlay of the histos with an iterative-Gaussian fit per histo
    (the common/plotModResAndKinks.plot1DResiduals pattern). With exactly two histos
    (ACTS vs Java) a bottom panel shows the Java/ACTS ratio. Returns a summary dict."""
    twoPads = len(histos) == 2
    c = r.TCanvas(name, name, 800, 800)

    top, bot = None, None
    if twoPads:
        top = r.TPad(name + "_top", "top", 0.0, 0.30, 1.0, 1.0)
        bot = r.TPad(name + "_bot", "bot", 0.0, 0.0, 1.0, 0.30)
        top.SetTicks(1, 1)
        bot.SetTicks(1, 1)
        top.SetLeftMargin(0.16)
        top.SetRightMargin(0.05)
        top.SetTopMargin(0.09)
        top.SetBottomMargin(0.015)
        bot.SetLeftMargin(0.16)
        bot.SetRightMargin(0.05)
        bot.SetTopMargin(0.02)
        bot.SetBottomMargin(0.16)
        top.Draw()
        bot.Draw()
        top.cd()
        if logY:
            top.SetLogy()
    else:
        c.SetTicks(1, 1)
        c.SetLeftMargin(0.16)
        c.SetRightMargin(0.05)
        c.SetTopMargin(0.09)
        c.SetBottomMargin(0.16)
        if logY:
            c.SetLogy()

    maximum = -1.0
    for h in histos:
        if h.GetMaximum() > maximum:
            maximum = h.GetMaximum()

    fits, plotProps = [], []
    for i, h in enumerate(histos):
        h.SetMarkerStyle(hcfg.markers[i % len(hcfg.markers)])
        h.SetMarkerColor(hcfg.colors[i % len(hcfg.colors)])
        h.SetLineColor(hcfg.colors[i % len(hcfg.colors)])
        h.SetLineWidth(3)
        h.GetXaxis().SetTitleSize(0.05)
        h.GetXaxis().SetTitleOffset(1.15)
        h.GetXaxis().SetLabelSize(0.05)
        h.GetYaxis().SetLabelSize(0.05)
        h.SetMaximum(maximum * 1.6)
        h.GetYaxis().SetRangeUser(0.0 if not logY else 1e-4, maximum * 1.6)
        h.Draw("p" if i == 0 else "psame")
        if not dofit:
            fit = None
        elif fitType == "chi2":
            fit = fitChi2Ndf(h, hcfg.colors[i % len(hcfg.colors)])
        else:
            fit = MakeFit(h, "singleGausIterative", hcfg.colors[i % len(hcfg.colors)],
                          sigmarange=sigmaRange)
        fits.append(fit)
        if fit and fitType == "chi2":
            fit.Draw("same")
            plotProps.append(" ndf_eff=%.1f" % fit.GetParameter(1))
        elif fit:
            fit.Draw("same")
            mu, sig = fit.GetParameter(1), fit.GetParameter(2)
            plotProps.append(" #mu=%.3f, #sigma=%.3f" % (mu, sig))
        else:
            plotProps.append(" mean=%.2f" % h.GetMean())

    leg = doLegend(list(histos), list(legends), legLoc, plotProps)
    if leg:
        leg.Draw()

    text = r.TLatex()
    text.SetNDC()
    text.SetTextFont(42)
    text.SetTextSize(0.04)
    text.SetTextColor(r.kBlack)
    text.DrawLatex(0.17, 0.93, hcfg.HpsText)

    # ---- bottom ratio panel (Java / ACTS) ----
    ratioG, rRange = None, None
    if twoPads:
        ratioG, rRange = _ratioGraph(histos[0], histos[1])
        bot.cd()
        ylo, yhi = (ratioRange if ratioRange else (rRange if rRange else (0.5, 1.5)))
        frame = bot.DrawFrame(histos[0].GetBinLowEdge(1), ylo,
                              histos[0].GetBinLowEdge(histos[0].GetNbinsX() + 1), yhi)
        frame.GetXaxis().SetTitle(histos[0].GetXaxis().GetTitle())
        frame.GetYaxis().SetTitle("Java / ACTS")
        frame.GetXaxis().SetTitleSize(0.075)
        frame.GetXaxis().SetLabelSize(0.075)
        frame.GetXaxis().SetTitleOffset(1.0)
        frame.GetYaxis().SetTitleSize(0.075)
        frame.GetYaxis().SetLabelSize(0.075)
        frame.GetYaxis().SetTitleOffset(0.65)
        line = r.TLine(histos[0].GetBinLowEdge(1), 1.0,
                       histos[0].GetBinLowEdge(histos[0].GetNbinsX() + 1), 1.0)
        line.SetLineStyle(r.kDashed)
        line.SetLineColor(r.kGray + 2)
        line.SetLineWidth(1)
        line.Draw("same")
        if ratioG is not None:
            ratioG.SetMarkerStyle(hcfg.markers[1])
            ratioG.SetMarkerColor(hcfg.colors[1])
            ratioG.SetLineColor(hcfg.colors[1])
            ratioG.SetLineWidth(1)
            ratioG.Draw("P same")
        top.cd()

    os.makedirs(outdir, exist_ok=True)
    c.SaveAs(os.path.join(outdir, name + hcfg.oFext))
    c.SaveAs(os.path.join(outdir, name + ".pdf"))

    summary = {}
    for lbl, h, fit in zip(legends, histos, fits):
        entry = {"rms": h.GetRMS(), "mean": h.GetMean()}
        if fit and fitType == "chi2":
            entry["fitNdf"] = fit.GetParameter(1)
        elif fit:
            entry["fitMu"] = fit.GetParameter(1)
            entry["fitSigma"] = fit.GetParameter(2)
        summary[lbl] = entry
    return summary


def printSummary(name, summary):
    print("  %s:" % name)
    for lbl, s in summary.items():
        if "rms" not in s:
            print("    %-24s %d points" % (lbl, s.get("points", 0)))
            continue
        msg = "    %-24s rms=%.3f" % (lbl, s["rms"])
        if "fitNdf" in s:
            msg += "  chi2 fit: ndf_eff=%.1f" % s["fitNdf"]
        elif "fitSigma" in s:
            msg += "  coreGaus: mu=%+.3f sigma=%.3f" % (s["fitMu"], s["fitSigma"])
        print(msg)


def makeAllPlots(fileName, outdir, keepHistograms=True):
    """All monitoring plots of one file (ACTS vs Java overlays, one PDF+PNG per plot).

    Returns {name: {"legends": [...], "summary": {...}}} for hps/make_slides.py."""
    acts = buildHistograms(fileName, "acts")
    java = buildHistograms(fileName, "java")
    results = {}
    graphData = None
    for name in hcfg.plotOrder:
        cfg = hcfg.config[name]
        if "specialGraph" in cfg:
            if graphData is None:
                graphData = buildChi2VsNhitsGraphs(fileName)
            data = graphData.get(name, {})
            if not data:
                print("  %s: no graph" % name)
                continue
            KEYS = {"ACTS KF": "acts", "ACTS KF (truncated)": "acts_trunc",
                    "Java KF": "java", "Java KF (truncated)": "java_trunc"}
            legends = [l for l in KEYS if KEYS[l] in data]
            data = {l: data[KEYS[l]] for l in legends}
            if name == "chi2ndf_ndfeff_vs_nhits":
                summary = plotGraphOverlay(name, data, legends, outdir, cfg["xtitle"],
                                           cfg["ytitle"], ylim=(0.0, 14.0), refLineNdf=True)
            else:
                summary = plotGraphOverlay(name, data, legends, outdir, cfg["xtitle"],
                                           cfg["ytitle"], ylim=(0.0, 3.0))
            printSummary(name, summary)
            results[name] = {"legends": legends, "summary": summary}
            continue
        histos, legends = [], []
        if name in acts:
            histos.append(acts[name]); legends.append("ACTS KF")
        if cfg["java"] and name in java:
            histos.append(java[name]); legends.append("Java KF")
        if not histos:
            print("  %s: no histos" % name)
            continue
        summary = plotOverlay(name, histos, legends, outdir,
                              logY=cfg["logY"], sigmaRange=cfg["sigmaRange"],
                              dofit=cfg.get("dofit", True),
                              fitType=cfg.get("fitType", "gaus"),
                              legLoc=cfg.get("legLoc", 4),
                              ratioRange=cfg.get("ratioRange"))
        printSummary(name, summary)
        results[name] = {"legends": legends, "summary": summary}
    return results
