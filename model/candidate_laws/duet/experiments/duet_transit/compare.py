"""Compare rest terms and source strengths with independent data on the same releases."""

from base64 import b64decode
import gzip
from hashlib import sha256
from itertools import product
import json
from math import asin, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.stats import beta

from . import audit, bands, decode, walk

BASE = Path(__file__).parent
STOPS = (1, 16, 65, 191, 347, 1024)
N = 1536
M = 192


def union(parts):
    out = []
    for a, b in sorted(parts):
        if a > b:
            continue
        if out and a <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], b))
        else:
            out.append((a, b))
    return out


def intersect(a, b):
    return union((max(x, z), min(y, w)) for (x, y), (z, w) in product(a, b))


def phases(hits):
    """Keep both branches on every lobe, including aliases above pi/2."""
    tail = 0.01 / (2 * 27)
    keep = [(0.0, pi)]
    for n, k in zip(STOPS, hits, strict=True):
        if not 0 <= k <= N:
            raise ValueError("Invalid sign count")
        lo = asin(sqrt(beta.ppf(tail, k, N - k + 1))) if k else 0.0
        hi = asin(sqrt(beta.isf(tail, k + 1, N - k))) if k < N else pi / 2
        lobes = []
        for j in range(2 * n):
            a, b = (lo, hi) if j % 2 == 0 else (pi / 2 - hi, pi / 2 - lo)
            lobes.append(((j * pi / 2 + a) / n - 1e-12, (j * pi / 2 + b) / n + 1e-12))
        keep = intersect(keep, lobes)
    return keep


def infer(totals, signs, mobile):
    source = decode.weight(*map(int, totals), comparisons=27)
    phase = phases(signs)
    terms = [
        (2 * sin(a / 2) / sqrt(bands.H), 2 * sin(b / 2) / sqrt(bands.H))
        for a, b in phase
    ]
    joint = intersect(terms, mobile)
    omega = [
        (
            2 * asin(min(1.0, a * sqrt(bands.H) / 2)),
            2 * asin(min(1.0, b * sqrt(bands.H) / 2)),
        )
        for a, b in joint
    ]
    return dict(
        signs=signs, source=source, phase=phase, terms=terms, joint=joint, omega=omega
    )


def factors(reading, coordinate):
    """Nonnegative factors fitting the measured amount and at least one band."""
    lo, hi = reading["source"]["halves"]
    if hi < 0:
        return []
    lo = max(0.0, lo)
    if lo == 0 and any(x == 0 for x, y in reading[coordinate]):
        return [(0.0, float("inf"))]
    return union(
        (lo / y, hi / x if x else float("inf")) for x, y in reading[coordinate] if y > 0
    )


def proportional(readings, coordinate):
    if any(not p[coordinate] for p in readings):
        return dict(possible=None, common=None)
    common = [(0.0, float("inf"))]
    for p in readings:
        common = intersect(common, factors(p, coordinate))
    return dict(
        possible=bool(common),
        common=[(a, b if b < float("inf") else None) for a, b in common],
    )


def report():
    raw = gzip.decompress((BASE / "rest.json.gz").read_bytes())
    graph = walk.report()["neighbours"]
    mobile = json.loads((BASE / "bands.json").read_bytes())["sets"]
    results = []
    payments = waits = 0
    assert len(mobile) == 3
    for blocks, old in zip(json.loads(raw), mobile, strict=True):
        signs = []
        totals = np.zeros(4, dtype=np.int64)
        for t, (n, digest, counts, records) in zip(STOPS, blocks, strict=True):
            assert n == t and len(records) == N and len(bytes.fromhex(digest)) == 32
            k, w = audit.capture(graph, records)
            payments += k
            waits += w
            pairs = np.frombuffer(b64decode(counts, validate=True), dtype="u1").reshape(
                N, 2, 20
            )
            assert pairs.max() <= M
            totals += decode.sums(pairs[:, 0], pairs[:, 1], M)
            signs.append(sum(row[1] for row in records))
        results.append(infer(totals, signs, old["bands"]))
    tests = {
        coord: {
            label: proportional(items, coord)
            for label, items in (("all", results), ("last_two", results[1:]))
        }
        for coord in ("joint", "omega")
    }
    return dict(
        sha256=sha256(raw).hexdigest(),
        payments=payments,
        waits=waits,
        panels=results,
        tests=tests,
    )


def save():
    if not __debug__:
        raise RuntimeError("Enable accounting checks")
    result = report()
    walk.save_result(BASE / "comparison.json", result)
    for p in result["panels"]:
        print(
            p["signs"],
            p["source"]["estimate"],
            p["source"]["halves"],
            p["terms"],
            p["joint"],
            p["omega"],
        )
    print(result["tests"], result["payments"], result["waits"])


if __name__ == "__main__":
    save()
