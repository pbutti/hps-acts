#!/usr/bin/env python3
"""Compare two (or more) HPS refit-chain monitoring files (plot comparison).

The same plot set as hps/plot_pulls.py, but the histos come from several monitoring
ROOT files (e.g. two chain versions, two geometries, two material models) and are
overlaid with an iterative-Gaussian core fit each.

Usage (from the hps-acts root):
    python3 tools/plots/hps/compare_monitoring.py -r ref.root -c cand.root -o ./plots_cmp -l ref,cand
    python3 tools/plots/hps/compare_monitoring.py -r a.root -c b.root -o ./plots_cmp --series java
"""

import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from hps import hpsConfiguration as hcfg
from hps import monitoring_io as mio


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--reference", "-r", required=True, help="reference monitoring .root")
    ap.add_argument("--candidate", "-c", required=True, help="candidate monitoring .root")
    ap.add_argument("--output_dir", "-o", default="./hps_monitoring_cmp")
    ap.add_argument("--labels", "-l", type=lambda s: s.split(","), default=None,
                    help="labels for the plots (default: input file basenames)")
    ap.add_argument("--series", default="acts", choices=["acts", "java"],
                    help="which fitter series to compare (default: acts)")
    args = ap.parse_args()

    files = [args.reference, args.candidate]
    for f in files:
        if not os.path.exists(f):
            print("HPSACTS_SKIP %s does not exist" % f)
            return 0

    labels = args.labels if args.labels else [os.path.splitext(os.path.basename(f))[0] for f in files]

    print("compare_monitoring (%s): %s" % (args.series, " vs ".join(files)))
    histosPerFile = [mio.buildHistograms(f, args.series) for f in files]

    for name in hcfg.plotOrder:
        cfg = hcfg.config[name]
        if "specialGraph" in cfg or "special" in cfg:
            continue  # graph/lasthit specials are per-file diagnostics, not file comparisons
        histos = [h[name] for h in histosPerFile if name in h]
        if not histos:
            print("  %s: no histos" % name)
            continue
        summary = mio.plotOverlay(name + "_cmp", histos, labels[:len(histos)], args.output_dir,
                                  logY=cfg["logY"], sigmaRange=cfg["sigmaRange"],
                                  dofit=cfg.get("dofit", True),
                                  fitType=cfg.get("fitType", "gaus"))
        mio.printSummary(name, summary)

    print("HPS MONITORING COMPARISON DONE")
    return 0


if __name__ == "__main__":
    sys.exit(main())
