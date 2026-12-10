#!/usr/bin/env python3
"""The standing monitoring test of the HPS refit chain (sequencer plan section 3b, Component 6).

Runs the refit chain (hps_refit_chain.py) over the first N events with HpsFitComparisonWriter on
(--monitoring), then asserts the writer's JSON summary against the committed expectations
(tests/monitoring_expectations.json). The expectations are the measured numbers of the 200-event
muon sample with loose tolerances: the goal is regression monitoring (a chain change that moves
geometry, material, field, conventions or the java source must move these numbers), not a physics
assertion. Exact where the numbers are known-stable: the event/track/hit counts.

Expectation file format::

    "exact":   { "<dotted json key>": <integer>, ... }          must match exactly
    "checks":  [ {"key": "<dotted key, '*' allowed>",
                  "expect": <number>, "tol": <number>},         abs(value - expect) <= tol
                 {"key": "<dotted key with '*'>", "absmax": <number>}]   every matched leaf
    "required": ["<dotted key, '*' allowed>", ...]             must exist

Prints "HPSACTS_SKIP" and exits 0 when the input file is missing (CTest data-test pattern); the
chain itself prints it first. Prints "MONITORING TEST PASSED" on success.
"""

import argparse
import json
import os
import subprocess
import sys


def leaf_values(summary, dotted_key):
    """All numeric leaves of `summary` under a dotted key path; '*' matches any key."""
    parts = dotted_key.split(".")
    found = []

    def walk(node, i):
        if i == len(parts):
            if isinstance(node, (int, float)) and not isinstance(node, bool):
                found.append(node)
            return
        if not isinstance(node, dict):
            return
        part = parts[i]
        if part == "*":
            for v in node.values():
                walk(v, i + 1)
        elif part in node:
            walk(node[part], i + 1)

    walk(summary, 0)
    return found


def get_leaf(summary, dotted_key):
    values = leaf_values(summary, dotted_key)
    if len(values) != 1:
        raise KeyError(f"{dotted_key}: expected exactly one numeric leaf, found {len(values)}")
    return values[0]


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", required=True, help="hps-java recon slcio")
    ap.add_argument("--geometry", required=True)
    ap.add_argument("--fieldmap", required=True)
    ap.add_argument("--events", type=int, default=200)
    ap.add_argument("--monitoring", required=True,
                    help="output ROOT file of the chain's --monitoring option")
    ap.add_argument("--expectations", default=os.path.join(here, "monitoring_expectations.json"))
    ap.add_argument("--chain", default=os.path.join(here, "..", "chains", "hps_refit_chain.py"))
    args = ap.parse_args()

    if not os.path.exists(args.input):
        print(f"HPSACTS_SKIP {args.input} does not exist")
        return 0

    with open(args.expectations) as f:
        expected = json.load(f)

    # --- run the chain (with the monitoring writer on) -----------------------------------------
    cmd = [sys.executable, args.chain, "--input", args.input, "--geometry", args.geometry,
           "--fieldmap", args.fieldmap, "--events", str(args.events),
           "--monitoring", args.monitoring]
    for key, value in expected.get("chain_arguments", {}).items():
        cmd += [f"--{key.replace('_', '-')}", str(value)]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if "HPSACTS_SKIP" in proc.stdout:
        print(proc.stdout.strip().splitlines()[-1])  # the chain's own skip line
        return 0
    if proc.returncode != 0 or "HPS REFIT CHAIN PASSED" not in proc.stdout:
        print(f"FAIL: the refit chain did not pass (returncode {proc.returncode})",
              file=sys.stderr)
        print(proc.stdout[-4000:], file=sys.stderr)
        print(proc.stderr[-4000:], file=sys.stderr)
        return 1

    # --- the JSON summary against the expectations ----------------------------------------------
    summary_path = os.path.splitext(args.monitoring)[0] + ".json"
    if not os.path.exists(summary_path):
        print(f"FAIL: the chain passed but {summary_path} was not written", file=sys.stderr)
        return 1
    with open(summary_path) as f:
        summary = json.load(f)

    n_fail = 0

    def fail(what):
        nonlocal n_fail
        n_fail += 1
        print(f"FAIL: {what}", flush=True)

    for key, value in expected.get("exact", {}).items():
        try:
            actual = get_leaf(summary, key)
        except KeyError as e:
            fail(str(e))
            continue
        if actual != value:
            fail(f"{key}: expected {value}, got {actual}")

    for check in expected.get("checks", []):
        key = check["key"]
        values = leaf_values(summary, key)
        if not values:
            fail(f"{key}: no such key in the summary")
            continue
        if "expect" in check:
            tol = check.get("tol", 0.0)
            for v in values:
                if abs(v - check["expect"]) > tol:
                    fail(f"{key}: expected {check['expect']} +- {tol}, got {v}")
        elif "absmax" in check:
            for v in values:
                if abs(v) > check["absmax"]:
                    fail(f"{key}: |{v}| > {check['absmax']}")

    for key in expected.get("required", []):
        if not leaf_values(summary, key):
            fail(f"{key}: required key missing from the summary")

    # --- the ROOT trees carry the same row counts ----------------------------------------------
    if os.path.exists(args.monitoring):
        try:
            import uproot
            with uproot.open(args.monitoring) as root_file:
                n_tracks = int(root_file["tracks"].num_entries)
                n_hits = int(root_file["hits"].num_entries)
            if n_tracks != get_leaf(summary, "nFittedTracks"):
                fail(f"tracks tree has {n_tracks} rows, the summary {get_leaf(summary, 'nFittedTracks')}")
            if n_hits != get_leaf(summary, "nHits"):
                fail(f"hits tree has {n_hits} rows, the summary {get_leaf(summary, 'nHits')}")
        except ImportError:
            print("note: uproot not available: the ROOT tree row counts were not cross-checked")

    if n_fail == 0:
        print("MONITORING TEST PASSED")
        return 0
    print(f"{n_fail} CHECKS FAILED", file=sys.stderr)
    return 1


if __name__ == "__main__":
    sys.exit(main())
