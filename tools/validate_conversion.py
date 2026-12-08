#!/usr/bin/env python3
"""Cross-check a converted .slcio (read with C++ LCIO via pyLCIO) against the jsonl export.
Usage: validate_conversion.py converted.slcio events.jsonl [nmax]"""
import json, sys
from pyLCIO import IOIMPL

slcio, jsonl = sys.argv[1], sys.argv[2]
nmax = int(sys.argv[3]) if len(sys.argv) > 3 else 10**9
r = IOIMPL.LCFactory.getInstance().createLCReader()
r.open(slcio)
jf = open(jsonl)
n = ntrk = nclu = 0
max_dpar = max_dpos = 0.0
nraw_id, bad_id = [0], [0]
for evt in r:
    j = json.loads(jf.readline())
    assert evt.getEventNumber() == j["event"], (evt.getEventNumber(), j["event"])
    trks = evt.getCollection("KalmanFullTracks")
    assert trks.getNumberOfElements() == len(j["tracks"])
    for t, jt in zip(trks, j["tracks"]):
        ts = t.getTrackState(1)  # AtIP
        par = [ts.getD0(), ts.getPhi(), ts.getOmega(), ts.getZ0(), ts.getTanLambda()]
        for a, b in zip(par, jt["params"]):
            max_dpar = max(max_dpar, abs(a - b) / max(1e-9, abs(b)))
        if abs(t.getChi2() - jt["chi2"]) > 1e-3 * max(1, jt["chi2"]) or t.getNdf() != jt["ndf"]:
            print("chi2/ndf mismatch evt", j["event"], t.getChi2(), jt["chi2"], t.getNdf(), jt["ndf"])
        ntrk += 1
    clus = evt.getCollection("StripClusterer_SiTrackerHitStrip1D")
    assert clus.getNumberOfElements() == len(j["clusters"])
    for c, jc in zip(clus, j["clusters"]):
        pos = c.getPosition()
        max_dpos = max(max_dpos, max(abs(pos[k] - jc["position"][k]) for k in range(3)))
        cid = (c.getCellID1() << 32) | (c.getCellID0() & 0xFFFFFFFF)
        if cid == 0 and c.getRawHits().size() > 0:  # hps-java leaves the strip-hit cellID at 0
            rh = c.getRawHits()[0]
            cid = (rh.getCellID1() << 32) | (rh.getCellID0() & 0xFFFFFFFF)
            nraw_id[0] += 1
        if cid != jc["cell_id"]:
            bad_id[0] += 1
        nclu += 1
    n += 1
    if n >= nmax:
        break
print("events %d  tracks %d  clusters %d" % (n, ntrk, nclu))
print("max relative |dparam| (AtIP state vs jsonl): %.3g" % max_dpar)
print("max |dpos| clusters (mm): %.3g" % max_dpos)
print("cluster cellIDs taken from raw hit: %d, mismatching jsonl: %d" % (nraw_id[0], bad_id[0]))
