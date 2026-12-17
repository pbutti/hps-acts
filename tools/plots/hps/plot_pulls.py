#!/usr/bin/env python3
"""HPS refit-chain pull/residual monitoring plots: ACTS Kalman vs the Java KF.

Reads the hps-acts HpsFitComparisonWriter output (hps_refit_monitoring.root) and
produces one canvas per plot (PDF + PNG) with the iterative-Gaussian core fit
per histogram. Slides collecting all plots: hps/make_slides.py.

Usage (from the hps-acts root, with the ROOT of the LCG view on PYTHONPATH):
    python3 tools/plots/hps/plot_pulls.py --input hps_refit_monitoring.root --output-dir ./plots
"""

import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from hps import monitoring_io as mio


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", "-i", required=True, help="hps_refit_monitoring.root")
    ap.add_argument("--output-dir", "-o", default="./hps_monitoring_plots")
    args = ap.parse_args()

    if not os.path.exists(args.input):
        print("HPSACTS_SKIP %s does not exist" % args.input)
        return 0

    print("plot_pulls: %s -> %s" % (args.input, args.output_dir))
    mio.makeAllPlots(args.input, args.output_dir)
    print("HPS PULL PLOTS DONE")
    return 0


if __name__ == "__main__":
    sys.exit(main())
