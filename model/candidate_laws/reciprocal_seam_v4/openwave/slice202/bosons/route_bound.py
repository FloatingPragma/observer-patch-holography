"""Bounds from finite paired cones on all compatible quantized field charts."""

from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
from math import isqrt
import json

from . import seam_extent
from .inputs import load


def shot(u, v, q):
    return {tuple(sorted((u, v))): F(q if u < v else -q)}


def add(x, y, scale=1):
    for k, v in y.items():
        x[k] = x.get(k, 0) + scale * v
        if not x[k]:
            del x[k]


def dot(x, y):
    return sum((v * y.get(k, 0) for k, v in x.items()), F(0))


def writes(t):
    # Follow the retained stock route even though the field chart has grown.
    a, b = t["source"]["offsets"]
    (rim,) = [f for f in t["faces"] if a in f and b in f]
    step = 1 if rim[(rim.index(a) + 1) % 6] != b else -1
    path = [rim[(rim.index(a) + step * i) % 6] for i in range(6)]
    assert path[-1] == b
    charges = {int(k): v[1] for k, v in t["stock"].items()}
    src = t["source"]["primary"][0]
    assert src == charges[a] - charges[b]
    moves = list(pairwise(path))
    pulses = []
    for u, v in moves + moves[-2::-1]:
        pulses.append(shot(u, v, charges[v] - charges[u]))
        charges[u], charges[v] = charges[v], charges[u]
    add(pulses[0], shot(a, b, src))
    return pulses


def transpose(cols):
    out = defaultdict(dict)
    for k, row in cols.items():
        for j, w in row.items():
            if w:
                out[j][k] = w
    return dict(out)


def apply(cols, x):
    result = {}
    for k, v in x.items():
        add(result, cols[k], v)
    return result


def trim(currents, rows):
    """Reduce an upper bound by subtracting exact gradients on closed stars."""
    stars = defaultdict(dict)
    for e in rows:
        stars[e[0]][e] = 1
        stars[e[1]][e] = -1
    safe = [
        s
        for _, s in sorted(stars.items())
        if all(len(rows[e]) == 2 for e in s) and not apply(rows, s)
    ]
    scale = 2**20
    values = {k: round(v * scale) for k, v in currents.items()}
    corr = {}
    for _ in range(20):
        for star in safe:
            n = sum(v * values.get(k, 0) for k, v in star.items())
            move = round(F(n, len(star)))
            if move:
                add(values, star, -move)
                add(corr, star, -move)
    assert not apply(rows, corr)
    new = currents.copy()
    add(new, corr, F(1, scale))
    return min(dot(new, new), dot(currents, currents))


def moments(t, faces):
    area = {k: F(n, 6) for k, (n, _) in enumerate(faces)}
    cols = {k: c for k, (_, c) in enumerate(faces)}
    rows = transpose(cols)
    pulses = writes(t)
    total = {}
    for j in pulses:
        add(total, j)
    [(rim, coef)] = [
        (k, w)
        for k, a in cols.items()
        for w in (3, -3)
        if total == {e: w * v for e, v in a.items() if v}
    ]
    chi = {rim: F(coef)}
    e, psi = {}, {}
    for j in pulses:
        add(e, j)
        assert all(len(rows[z]) == 2 for z in e)
        add(psi, e, F(-1, 3))
        phi = apply(rows, psi)
        magnetic = {k: v / area[k] for k, v in phi.items()}
        add(chi, magnetic, F(1, 3))
        rot = apply(cols, magnetic)
        add(e, rot, F(1, 3))
    assert e == apply(cols, chi)
    m0 = (
        sum(area[k] * v * v for k, v in chi.items())
        + trim(psi, rows)
        - dot(chi, phi) / 3
    )
    m1 = dot(e, e) + dot(phi, magnetic) - dot(e, rot) / 3
    rec = shot(*t["receiver"]["offsets"], 1)
    [(edge, _)] = rec.items()
    assert len(rows[edge]) == 2
    b0 = trim(rec, rows)
    b1 = sum(v * v / area[k] for k, v in rows[edge].items())
    return dot(rec, e), (m0, m1), (b0, b1)


def bracket(m0, m1, gain):
    """Round the two Jensen bounds outwards in millionths."""
    assert 0 < m1 <= 9 * m0
    scale = 10**6
    low = (gain * m1 * scale) ** 2 * F(4, 27)
    high = (gain * scale) ** 2 * m0 * m1 / (1 - m1 / (36 * m0))
    return F(isqrt(int(low)), scale), F(isqrt(int(high)) + 1, scale)


def floor(y, upper):
    """y is a lower bound for the squared argument of the first cosine."""
    assert 0 < y < 1 and 0 < upper < 1
    return (1 - upper / 2) * (y / 2 * (1 - y / 12)) ** 2 / (upper / 2) ** 2


def read():
    receipts = json.loads(seam_extent.OUT.read_bytes())
    data = load()
    assert receipts["manifest_sha256"] == data["manifest_sha256"]
    trials = []
    for t, entry in zip(data["light"], receipts["trials"], strict=True):
        if not t["source"]["primary"][0]:
            assert not entry["bypass"]
            continue
        field, m, b = moments(t, seam_extent.faces(t))
        lower, upper = bracket(*m, F(1, 36))
        lo, hi = bracket(*b, F(9))
        assert hi < F(81, 10)
        assert 0 < lower < upper < F(45, 100)
        signal = list(map(F, entry["bypass"]))
        assert field == signal[0] and len(signal) == 13
        rows = []
        for e in signal:
            assert 0 < e * e < min(36, 16 * lo)
            rows.append(
                dict(
                    electric=str(e),
                    normalized_floor=float(floor(e * e / (16 * hi), upper)),
                    raw_floor=float(floor(e * e / 36, upper)),
                )
            )
        trials.append(
            dict(
                source=t["source"]["offsets"],
                receiver=t["receiver"]["offsets"],
                kind=t["kind"],
                number=list(map(float, (lower, upper))),
                variance=list(map(float, (lo, hi))),
                free_stops=rows,
            )
        )
    return dict(
        manifest_sha256=receipts["manifest_sha256"],
        seam_extent_sha256=sha256(seam_extent.OUT.read_bytes()).hexdigest(),
        scope="Prepared coherent routes on compatible charts with calibrated vacuum and erasure.",
        units="Electric thirds. Floors bound minus W from below. Stop zero follows nine exchanges.",
        trials=trials,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
