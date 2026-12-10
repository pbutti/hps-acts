#!/usr/bin/env python3
"""First HPS Python chain on the ACTS Examples Sequencer (sequencer plan, section 3b, step 3):

    HpsLcioReader -> HpsLcioCheckAlgorithm

The reader decodes the hps-java recon slcio (clusters, KalmanFullTracks + TrackStates + bLocal,
MCParticles as acts SimParticles in the tracking frame, cluster and track truth, event info) onto
the whiteboard; the check algorithm validates the containers per event and accumulates the totals.
No geometry, no mapping: that is the refit chain's job (HpsMeasurementMaker).

Usage:
    lcio_reader.py --input muon_filt_readout_recon.slcio [--events N]
        [--expected-events N] [--expected-clusters N] [--expected-tracks N]
        [--expected-track-hits N] [--log-every N]

Prints "HPSACTS_SKIP" and exits 0 when the input file is missing (CTest data-test pattern).
Prints "LCIO READER CHAIN PASSED" on success.
"""

import argparse
import os
import sys

n_fail = 0


def check(ok, what):
    global n_fail
    if not ok:
        n_fail += 1
        print(f"FAIL: {what}", flush=True)
    return ok


def make_reader_chain(input, events=0, log_every=0, expect_totals=True,
                      expected_events=4816, expected_clusters=57332, expected_tracks=4430,
                      expected_track_hits=53611):
    """The reader + check pair of every HPS chain.

    Returns (reader, check_alg). `events` > 0 limits the run and disables the whole-file total
    checks (the check algorithm then only validates per-event consistency).
    """
    import acts
    import hpsacts

    reader_cfg = hpsacts.HpsLcioReader.Config()
    reader_cfg.input = input
    reader_cfg.logEvery = log_every
    reader = hpsacts.HpsLcioReader(reader_cfg, acts.logging.INFO)

    check_cfg = hpsacts.HpsLcioCheckAlgorithm.Config()
    if expect_totals and events <= 0:
        check_cfg.expectedEvents = expected_events
        check_cfg.expectedClusters = expected_clusters
        check_cfg.expectedTracks = expected_tracks
        check_cfg.expectedTrackHits = expected_track_hits
    return reader, hpsacts.HpsLcioCheckAlgorithm(check_cfg, acts.logging.INFO)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", required=True, help="hps-java recon slcio (patched LCIO reads it directly)")
    ap.add_argument("--events", type=int, default=0, help="process only the first N events (0: all)")
    ap.add_argument("--log-every", type=int, default=0, help="reader progress every N events")
    # expected totals of the whole file; 0 = no check (the 4816-event muon sample: 4816 events,
    # 57332 clusters, 4430 tracks, 53611 track hits, all on mapped clusters)
    ap.add_argument("--expected-events", type=int, default=4816)
    ap.add_argument("--expected-clusters", type=int, default=57332)
    ap.add_argument("--expected-tracks", type=int, default=4430)
    ap.add_argument("--expected-track-hits", type=int, default=53611)
    args = ap.parse_args()

    if not os.path.exists(args.input):
        print(f"HPSACTS_SKIP {args.input} does not exist")
        return 0

    import acts
    import hpsacts

    reader, check_alg = make_reader_chain(
        args.input, events=args.events, log_every=args.log_every,
        expected_events=args.expected_events, expected_clusters=args.expected_clusters,
        expected_tracks=args.expected_tracks, expected_track_hits=args.expected_track_hits)

    check(isinstance(reader, acts.examples.IReader), "HpsLcioReader is not an acts.examples.IReader")

    seq = acts.examples.Sequencer(events=(args.events if args.events > 0 else None),
                                  numThreads=1, logLevel=acts.logging.INFO)
    seq.addReader(reader)
    seq.addAlgorithm(check_alg)
    seq.run()

    print(f"reader chain: {check_alg.nEvents} events, {check_alg.nClusters} clusters "
          f"({check_alg.nClustersWithTruth} with truth), {check_alg.nTracks} tracks "
          f"({check_alg.nTracksWithParticle} with a matched particle), "
          f"{check_alg.nTrackHits} track hits ({check_alg.nTrackHitsUnmapped} unmapped)")
    check(check_alg.nTrackHitsUnmapped == 0, f"{check_alg.nTrackHitsUnmapped} track hits are not on a cluster")
    if args.events <= 0:
        ok = (check_alg.nEvents == args.expected_events and check_alg.nClusters == args.expected_clusters
              and check_alg.nTracks == args.expected_tracks and check_alg.nTrackHits == args.expected_track_hits)
        check(ok, "file totals differ from the expected 4816-event muon-sample numbers")

    if n_fail == 0:
        print("LCIO READER CHAIN PASSED")
        return 0
    print(f"{n_fail} CHECKS FAILED", file=sys.stderr)
    return 1


if __name__ == "__main__":
    sys.exit(main())
