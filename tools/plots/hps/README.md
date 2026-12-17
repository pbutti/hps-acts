# hps — HPS ACTS refit-chain monitoring plots

The HPS plot package of hps-acts (vendored here 2026-12-12 from indetmplib, where it was
developed; all HPS plot work lives in hps-acts now). indetmplib is used READ-ONLY for its
general plotting API: iterative-Gaussian core fits (`common.alignmentUtils.singleGausIterative`),
`common.io.doLegend`, the standard colour/marker sets. Its root is found via $INDETMPLIB_DIR,
else the sibling checkout <hps-acts>/../../actso2/indetmplib.

Input: `hps_refit_monitoring.root` from
`hps-acts/python/chains/hps_refit_chain.py` (trees `tracks`, `hits`).

```bash
# ACTS KF vs Java KF in one monitoring file (17 separate PDF+PNG plots):
python3 tools/plots/hps/plot_pulls.py -i hps_refit_monitoring.root -o ./hps_pulls

# slides: all plots as separate PDFs + a beamer deck collecting them
# (core mu/sigma per histogram in the frame subtitles):
python3 tools/plots/hps/make_slides.py -i hps_refit_monitoring.root -o ./hps_pulls

# compare two monitoring files (chain versions, geometries, material models):
python3 tools/plots/hps/compare_monitoring.py -r ref.root -c cand.root -o ./hps_pulls_cmp -l ref,cand --series acts
```

Plots (per canvas, ACTS superimposed on Java, iterative-Gaussian core fit each):
pulls vs truth (d0, z0, phi, theta, q/p), parameter residuals (fit − truth),
hits on track, chi2/ndf, per-hit u residuals, the measurement pull of each
track's LAST hit (truth track parameters exist at the perigee only, so there is
no parameter pull vs truth at the last hit), cluster-minus-simhit u/w residuals.
Printed summary: histogram rms (within the plotted range) and the fitted core
mu/sigma — on the 2026-12-10 single-muon sample the theta pull shows rms 1.14
with core sigma ~1.0 for both fitters: the excess lives in the non-Gaussian
scattering tails (see HPS/pulls_acts_java.md).
