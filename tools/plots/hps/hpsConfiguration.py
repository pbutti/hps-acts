# HPS refit-chain monitoring plot configuration.
#
# Reads the hps-acts HpsFitComparisonWriter output (hps_refit_monitoring.root:
# `tracks` and `hits` trees) and follows the indetmplib conventions:
#  - plot definitions live in a `config` dict (see common/plotConfiguration.py);
#  - 1D pulls/residuals are fitted with the iterative Gaussian
#    (common.alignmentUtils.singleGausIterative via MakeFit).
#
# Usage: python3 hps/plot_pulls.py --input hps_refit_monitoring.root --output-dir ./plots
#        python3 hps/compare_monitoring.py -r ref.root -c cand.root -o ./plots_cmp

import ROOT as r

# ---------------------------------------------------------------- style

HpsText = "#bf{#it{HPS-ACTS}} Work In Progress"
FullText = [
    HpsText,
    "single-#mu MC, HPS_Run2021Pass1_v10-dev_14272",
    "truth refit, beam-spot perigee, silicon-only material",
]

colors = [r.kBlack, r.kRed + 2, r.kBlue + 2, r.kGreen + 3, r.kYellow + 2]
markers = [r.kFullCircle, r.kOpenCircle, r.kFullSquare, r.kOpenSquare, r.kFullTriangleUp]

oFext = ".png"

# ---------------------------------------------------------------- plot definitions
#
# Each entry builds one canvas. Fields:
#   tree        : TTree in the monitoring file ("tracks" or "hits")
#   acts        : ROOT column expression of the ACTS quantity (C++ syntax, RDataFrame)
#   actsSel     : C++ selection for the ACTS quantity ("" = all)
#   java        : same for the Java Kalman quantity ("" = not defined)
#   javaSel     :
#   xtitle      : x axis title
#   bins        : (nbins, xlow, xhigh)
#   sigmaRange  : iterative-Gaussian fit range in units of the fitted sigma
#   logY        : draw the y axis logarithmic

config = {}

_PULLS = [
    ("pull_d0", "d_{0} pull", 0),
    ("pull_z0", "z_{0} pull", 1),
    ("pull_phi", "#phi pull", 2),
    ("pull_theta", "#theta pull", 3),
    ("pull_qoverp", "q/p pull", 4),
]

for _name, _title, _i in _PULLS:
    config[_name] = {
        "tree": "tracks",
        "acts": "pullsActs[%d]" % _i,
        "actsSel": "hasTruth == 1",
        "java": "pullsJava[%d]" % _i,
        "javaSel": "hasTruth == 1 && hasJava == 1",
        "xtitle": _title,
        "bins": (100, -6.0, 6.0),
        "sigmaRange": 2.0,
        "logY": False,
    }

config["hit_u_residual"] = {
    "tree": "hits",
    "acts": "resActs",
    "actsSel": "",
    "java": "resJava",
    "javaSel": "hasJavaState == 1",
    "xtitle": "hit u residual [mm]",
    "bins": (100, -0.3, 0.3),
    "sigmaRange": 2.0,
    "logY": True,
}

config["cluster_simhit_u_residual"] = {
    "tree": "hits",
    "acts": "resUSim",
    "actsSel": "nSimHits > 0",
    "java": "",
    "javaSel": "",
    "xtitle": "cluster #minus simhit u residual [mm]",
    "bins": (100, -0.2, 0.2),
    "sigmaRange": 2.0,
    "logY": True,
}

config["cluster_simhit_w_residual"] = {
    "tree": "hits",
    "acts": "resWSim",
    "actsSel": "nSimHits > 0",
    "java": "",
    "javaSel": "",
    "xtitle": "cluster #minus simhit w residual [mm]",
    "bins": (100, -0.05, 0.05),
    "sigmaRange": 2.0,
    "logY": True,
}

config["chi2ndf"] = {
    "tree": "tracks",
    "acts": "actsChi2 / actsNdf",
    "actsSel": "actsNdf > 0",
    "java": "javaChi2 / javaNdf",
    "javaSel": "javaNdf > 0",
    "xtitle": "#chi^{2}/ndf",
    "bins": (100, 0.0, 8.0),
    "sigmaRange": 2.0,
    "logY": True,
    # chi2/ndf of a track with n ndf is chi2(n)/n: fit with the one-parameter
    # chi-square pdf (free parameter = effective ndf), NOT a Gaussian
    "fitType": "chi2",
}

# ------------------------------------------------------------------ parameter residuals (fit - truth)

_RES = [
    ("res_param_d0", "d_{0} residual (fit #minus truth) [mm]", 0, (-2.0, 2.0)),
    ("res_param_z0", "z_{0} residual (fit #minus truth) [mm]", 1, (-0.25, 0.25)),
    ("res_param_phi", "#phi residual (fit #minus truth) [rad]", 2, (-0.02, 0.02)),
    ("res_param_theta", "#theta residual (fit #minus truth) [mrad]", 3, (-4.0, 4.0)),
    ("res_param_qoverp", "q/p residual (fit #minus truth) [1/GeV]", 4, (-0.25, 0.25)),
]

for _name, _title, _i, (_lo, _hi) in _RES:
    _scale = " * 1000." if _name == "res_param_theta" else ""
    config[_name] = {
        "tree": "tracks",
        "acts": "(actsParams[%d] - truthParams[%d])%s" % (_i, _i, _scale),
        "actsSel": "hasTruth == 1",
        "java": "(javaParams[%d] - truthParams[%d])%s" % (_i, _i, _scale),
        "javaSel": "hasTruth == 1 && hasJava == 1",
        "xtitle": _title,
        "bins": (100, _lo, _hi),
        "sigmaRange": 2.0,
        "logY": False,
    }

# ------------------------------------------------------------------ hits on track

config["nhits"] = {
    "tree": "tracks",
    "acts": "nHits",
    "actsSel": "",
    "java": "javaNdf + 5",
    "javaSel": "hasJava == 1 && javaNdf >= 0",  # javaNdf defaults to 0 when no Java
                                              # match: without hasJava those tracks
                                              # pile up at nHits = 5 (fake spike)
    "xtitle": "hits on track",
    "bins": (14, 1.5, 15.5),
    "sigmaRange": 2.0,
    "logY": True,
    "dofit": False,
    "legLoc": 1,           # legend bottom right (off the markers)
    "ratioRange": (0.2, 2.0),  # cap the Java/ACTS ratio panel
}

# ------------------------------------------------------------------ last-hit pulls
#
# Truth parameters exist only at the beam-spot perigee (no truth track state at the
# last hit is in the monitoring), so "pulls at the lastHit" are the per-hit
# measurement pulls of each track's last hit (sorted along the beam; the hits tree
# is monotonic in trackGlobal and filled in measurement order, so the last row of
# each track is its last hit).

config["lasthit_u_pull"] = {
    "special": "lasthit",
    "tree": "hits",
    "acts": "pullActs",
    "actsSel": "",
    "java": "",
    "javaSel": "",
    "xtitle": "last-hit u pull (ACTS KF)",
    "bins": (100, -6.0, 6.0),
    "sigmaRange": 2.0,
    "logY": True,
}

config["lasthit_u_residual"] = {
    "special": "lasthit",
    "tree": "hits",
    "acts": "resActs",
    "actsSel": "",
    "java": "resJava",
    "javaSel": "hasJavaState == 1",
    "xtitle": "last-hit u residual [mm]",
    "bins": (100, -0.3, 0.3),
    "sigmaRange": 2.0,
    "logY": True,
}

# ------------------------------------------------------------------ chi2/ndf in bins of NHits
#
# Graph plots (specialGraph): built per NHits value from the tracks tree, one
# point per sufficiently populated NHits bin, ACTS superimposed on Java.

config["chi2ndf_mean_vs_nhits"] = {
    "specialGraph": "chi2ndf_vs_nhits",
    "series": ["acts", "java"],
    "xtitle": "hits on track",
    "ytitle": "#chi^{2}/ndf (mean per NHits bin)",
    "logY": False,
}

config["chi2ndf_ndfeff_vs_nhits"] = {
    "specialGraph": "chi2ndf_vs_nhits",
    "ndfEff": True,
    "series": ["acts", "java"],
    "xtitle": "hits on track",
    "ytitle": "fitted ndf_{eff} (#chi^{2}(n)/n pdf)",
    "logY": False,
}

# Order of the pages in the output.
plotOrder = [
    "pull_d0", "pull_z0", "pull_phi", "pull_theta", "pull_qoverp",
    "res_param_d0", "res_param_z0", "res_param_phi", "res_param_theta", "res_param_qoverp",
    "nhits", "chi2ndf", "chi2ndf_mean_vs_nhits", "chi2ndf_ndfeff_vs_nhits",
    "hit_u_residual", "lasthit_u_pull", "lasthit_u_residual",
    "cluster_simhit_u_residual", "cluster_simhit_w_residual",
]

# Slide captions (hps/make_slides.py): what each plot shows.
captions = {
    "pull_d0": "d_{0} pull vs truth at the beam-spot perigee",
    "pull_z0": "z_{0} pull vs truth",
    "pull_phi": "#phi pull vs truth",
    "pull_theta": "#theta pull vs truth",
    "pull_qoverp": "q/p pull vs truth",
    "res_param_d0": "d_{0} residual (fit #minus truth), [mm]",
    "res_param_z0": "z_{0} residual, [mm]",
    "res_param_phi": "#phi residual, [rad]",
    "res_param_theta": "#theta residual, [mrad]",
    "res_param_qoverp": "q/p residual, [1/GeV]",
    "nhits": "hits on track (ACTS: all fitted proto tracks of the chain - truth-seeded tracks "
             "incl. those Java does not reconstruct on the truth chain, the KalmanFullTracks "
             "themselves on the java chain; Java: KalmanFullTracks, hits = ndf+5, matched "
             "tracks only)",
    "chi2ndf": "#chi^{2}/ndf, fitted with the one-parameter #chi^{2}(n)/n pdf (effective ndf)",
    "chi2ndf_mean_vs_nhits": "mean #chi^{2}/ndf per NHits bin, full vs truncated (#chi^{2}/ndf < 4)",
    "chi2ndf_ndfeff_vs_nhits": "effective ndf from the #chi^{2}(n)/n fit per NHits bin, full vs truncated; dashed line = nominal ndf = NHits#minus5",
    "hit_u_residual": "per-hit u residual, all hits on track",
    "lasthit_u_pull": "measurement pull of each track's LAST hit (ACTS; no per-hit Java pull in the monitoring)",
    "lasthit_u_residual": "u residual of each track's last hit",
    "cluster_simhit_u_residual": "cluster #minus matched SimTrackerHit, u (digitization canary)",
    "cluster_simhit_w_residual": "cluster #minus matched SimTrackerHit, w (geometry canary)",
}
