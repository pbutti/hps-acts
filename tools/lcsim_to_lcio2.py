#!/usr/bin/env python3
"""
Rewrite an lcsim-written (hps-java) .slcio file so that C++ LCIO 2.x can read it.

Problem: lcsim tags every SIO block as LCIO version 3.0, but writes the
LCParameters layout of LCIO <= 2.16 (int, float, string -- no double section).
C++ LCIO sees version > 2.16, expects a double-parameter count, and reads past
the end of the block ("Can't read 4 bytes out of buffer").

Per-type differences (lcsim writer vs C++ LCIO 2.23 reader):
  * LCParameters (event header + every collection): no double section -> need <= 2.16
  * SimTrackerHit: no 'quality' int                                     -> need <= 2.7
  * Track: lcsim 4.5 writes an extra float per TrackState (bLocal, the field
    |B| used for omega) between tanLambda and the covariance matrix
    (org.lcsim.lcio.SIOTrack.write, version >= 3000). No C++ LCIO version has
    it -> the word is stripped from each TrackState (value is lost; the
    patched C++ LCIO reads the original files directly and keeps it).
Fix: decompress each record, re-stamp every block version (2.16 by default,
per-type overrides below, chosen from the collection types listed in the
preceding LCEventHeader record), write back uncompressed (or recompressed with -z).
Usage: lcsim_to_lcio2.py in.slcio out.slcio [--version 2.16] [-z]
"""
import argparse, struct, zlib

REC_MARKER, BLK_MARKER = 0xABADCAFE, 0xDEADBEEF


def pad4(n):
    return (n + 3) // 4 * 4


TYPE_VERSION = {"SimTrackerHit": (2, 7)}


def read_header_types(raw):
    """Return {collection name: type} from an EventHeader block."""
    def i32(p):
        return struct.unpack_from(">i", raw, p)[0]

    def sstr(p):
        n = i32(p)
        return raw[p + 4 : p + 4 + n].decode(), p + 4 + pad4(n)

    p = 16 + pad4(i32(12))  # skip block header + block name
    p += 4 + 4 + 8  # run, event, timestamp
    _, p = sstr(p)  # detector name
    types = {}
    ncol = i32(p)
    p += 4
    for _ in range(ncol):
        name, p = sstr(p)
        typ, p = sstr(p)
        types[name] = typ.replace("_subset", "")
    return types


TRBIT_HITS = 31
# lcsim 4.5 TrackState record: location, 5 params, bLocal, cov[15], reference point[3]
TRACKSTATE_HEAD_WORDS = 1 + 5  # location, d0 phi omega z0 tanLambda
TRACKSTATE_TAIL_WORDS = 15 + 3  # cov, reference point


def strip_track_blocal(body):
    """body = Track collection block payload (after block name). Returns new payload."""
    w = list(struct.unpack(">%di" % (len(body) // 4), body))
    out, i = [], 0

    def take(n):
        nonlocal i
        out.extend(w[i : i + n])
        i += n

    flag = w[0]
    take(1)
    for kind in ("int", "float", "string"):  # collection parameters (no doubles)
        nkeys = w[i]
        take(1)
        for _ in range(nkeys):
            take(1 + (w[i] + 3) // 4)  # key string
            nv = w[i]
            take(1)
            for _ in range(nv):
                take(1 + (w[i] + 3) // 4 if kind == "string" else 1)
    nobj = w[i]
    take(1)
    for _ in range(nobj):
        take(1)  # type
        nstates = w[i]
        take(1)
        for _ in range(nstates):
            take(TRACKSTATE_HEAD_WORDS)
            i += 1  # drop bLocal
            take(TRACKSTATE_TAIL_WORDS)
        take(5)  # chi2, ndf, dEdx, dEdxError, radiusOfInnermostHit
        nhn = w[i]
        take(1 + nhn)
        ntrk = w[i]
        take(1 + ntrk)
        if flag & (1 << TRBIT_HITS):
            nh = w[i]
            take(1 + nh)
        take(1)  # pointer tag
    if i != len(w):
        raise RuntimeError("Track block parse mismatch: %d of %d words" % (i, len(w)))
    return struct.pack(">%di" % len(out), *out)



def patch_blocks(raw, default, types):
    src = bytes(raw)
    out = bytearray()
    p = 0
    while p < len(src):
        blen, marker, _, nlen = struct.unpack_from(">IIII", src, p)
        if marker != BLK_MARKER or blen == 0:
            raise RuntimeError("bad block marker at offset %d" % p)
        name = src[p + 16 : p + 16 + nlen].decode()
        typ = types.get(name, "")
        major, minor = TYPE_VERSION.get(typ, default)
        hdr_len = 16 + pad4(nlen)
        hdr = bytearray(src[p : p + hdr_len])
        body = src[p + hdr_len : p + blen]
        if typ == "Track":
            body = strip_track_blocal(body)
        struct.pack_into(">II", hdr, 0, hdr_len + len(body), marker)
        struct.pack_into(">I", hdr, 8, (major << 16) | minor)
        out += hdr + body
        p += blen
    return bytes(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inp")
    ap.add_argument("out")
    ap.add_argument("--version", default="2.16")
    ap.add_argument("-z", action="store_true", help="recompress records")
    a = ap.parse_args()
    major, minor = (int(x) for x in a.version.split("."))
    data = open(a.inp, "rb").read()
    out = open(a.out, "wb")
    pos, nrec = 0, 0
    types = {}
    while pos < len(data):
        hl, marker, opt, dlen, ulen, nlen = struct.unpack_from(">IIIIII", data, pos)
        if marker != REC_MARKER:
            raise RuntimeError("bad record marker at offset %d" % pos)
        name = data[pos + 24 : pos + 24 + nlen]
        payload = data[pos + hl : pos + hl + dlen]
        raw = zlib.decompress(payload) if opt & 1 else payload
        if name.rstrip(b"\0") == b"LCEventHeader":
            types = read_header_types(raw)
        raw = patch_blocks(raw, (major, minor), types)
        if a.z:
            body, nopt = zlib.compress(raw), opt | 1
        else:
            body, nopt = raw, opt & ~1
        nhl = 24 + pad4(nlen)
        out.write(struct.pack(">IIIIII", nhl, REC_MARKER, nopt, len(body), len(raw), nlen))
        out.write(name + b"\0" * (pad4(nlen) - nlen))
        out.write(body + b"\0" * (pad4(len(body)) - len(body)))
        pos += hl + pad4(dlen)
        nrec += 1
    print("wrote %d records to %s" % (nrec, a.out))


if __name__ == "__main__":
    main()
