"""Opening, reversal, movement, energy and terminal observer tests on one active law."""

import argparse
from fractions import Fraction
import json
from math import factorial
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import expm_multiply

from ....reciprocal_seam.electric import swap_term
from ...runner import check
from ..pivot.winding import RING, ARM, stations
from ..work.source_check import PINS, RELEASE, SEED, sphere
from .law import G, Link, Record, build

EDGES = tuple((j, (j + 1) % 6) for j in range(6))
READS = (0, 1, 2, 3, 4, 6, 8, 12, 16, 18)
RADIUS = 200
OUT = Path(__file__).with_name("result.json")


def truncation(radius, t):
    x = Fraction(22 * t, 7)
    assert x < radius + 2
    return 2 * x ** (radius + 1) / factorial(radius + 1) / (1 - x / (radius + 2))


def initial(r):
    return Record((6, 0, 0, 0, 0, 0), (r,) * 6, (0,) * 6)


def terminal_swap(w, edges, alternate=False):
    """Book the compensated swap on one of two arcs chosen from the occupied ends."""
    u, c = w.tags.index(4), w.tags.index(5)
    a, b = sorted((u, c))
    if len(edges) == 1:
        use_interval = True
    else:
        use_interval = (b - a <= 3) != alternate
    if use_interval:
        links = range(a, b)
    else:
        links = tuple(range(b, 6)) + tuple(range(a))
    direction = 1 if (a == c) == use_interval else -1
    f = list(w.field)
    for k in links:
        f[k] += 3 * direction
    tags = list(w.tags)
    tags[u], tags[c] = 5, 4
    return Record(tuple(tags), tuple(f), w.collars)


def classify(words, edges):
    ix = {w: i for i, w in enumerate(words)}
    hits = []
    pairs = []
    for i, w in enumerate(words):
        if 6 in w.tags:
            assert not any(w.collars) and w.tags[0] == 6
            continue
        u, c = w.tags.index(4), w.tags.index(5)
        occupied = {u, c}
        assert sum(bool(x) for x in w.collars) == 1
        sep = min(abs(c - u), 6 - abs(c - u))
        hits.append((i, sep, c, 0 not in occupied))
        if sep != 1:
            continue
        m = next(k for k, e in enumerate(edges) if set(e) == occupied)
        a, b, f, z = w.local(m, edges[m])
        t = swap_term(a, b, f)
        v = w.replace(m, edges[m], Link(t.left, t.right, t.flux, z))
        # A missing partner at a numerical cut is outside the compressed support.
        pairs.append((i, ix.get(v, len(words)), m))
    paths = np.array(
        [
            [
                ix.get(terminal_swap(words[i], edges, other), len(words))
                for i, *_ in hits
            ]
            for other in (False, True)
        ]
    )
    return np.array(hits, dtype=int).T, np.array(pairs, dtype=int).T, paths


def readings(a, k, d, labels):
    (i, sep, c, away), (p, q, m), paths = labels
    dist = abs(a) ** 2
    assert abs(sum(dist) - 1) < 1e-10

    def prob(ids):
        return float(dist[ids].sum())

    def kinetic(v):
        return float(np.vdot(v, k @ v).real)

    open_copy = np.zeros_like(a)
    open_copy[i] = a[i]
    fixed = a - open_copy
    b = np.append(a, 0.0)
    odd = (dist[p] - (b[p].conj() * b[q]).real) / 2
    joint = (dist[i] - (b[i].conj() * b[paths]).real) / 2
    assert abs(joint[0, sep == 1].sum() - odd.sum()) < 1e-11
    electric = float(dist @ d)
    exchange = kinetic(a)
    copied = kinetic(open_copy) + kinetic(fixed)
    return dict(
        open=prob(i),
        adjacent=prob(p),
        apart=prob(i[sep > 1]),
        away=prob(i[away == 1]),
        lower_three_steps=prob(i[c == 3]),
        odd=float(sum(odd)),
        odd_short=float(joint[0].sum()),
        odd_long=float(joint[1].sum()),
        odd_opposite=float(sum(odd[m == 3])),
        double_return=prob([0]),
        electric=electric,
        exchange=exchange,
        copy_cost=copied - exchange,
    )


def trial(r, ring=True, radius=RADIUS, stops=READS):
    edges = EDGES if ring else EDGES[:1]
    start = initial(r) if ring else Record((6, 0), (r,), (0,))
    words, k, d, h = build(start, edges, radius)
    assert max(abs(k).sum(axis=1).A1 - k.diagonal()) <= 4 * G + 1e-13
    labels = classify(words, edges)
    launch = np.zeros(len(words))
    launch[0] = 1.0
    seq = expm_multiply(-1j * h, launch, start=0, stop=max(stops), num=1 + max(stops))
    rows = []
    for t in stops:
        a = seq[t]
        x = readings(a, k, d, labels)
        assert abs(x["electric"] + x["exchange"] - h[0, 0]) < 1e-9
        rows.append(dict(count=t, **{y: round(float(z), 10) for y, z in x.items()}))
    return dict(circulation=r, columns=len(words), initial=float(h[0, 0]), stops=rows)


def run(mounted=False):
    stations(sphere(1, mounted)[0])
    return dict(
        release=RELEASE,
        seed=SEED,
        level=1,
        manifest_sha256=PINS[1][0],
        archive_sha256=PINS[1][1],
        ring=list(RING),
        arm=list(ARM),
        radius=RADIUS,
        norm_bound=float(truncation(RADIUS, max(READS))),
        one=[trial(r, False) for r in (0, -3)],
        six=[trial(r) for r in (0, -3)],
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    p.add_argument("--mounted", action="store_true")
    args = p.parse_args()
    result = run(args.mounted)
    if args.write:
        OUT.write_text(json.dumps(result, indent=2) + "\n")
    check(result, json.loads(OUT.read_text()))
    for label in ("one", "six"):
        for case in result[label]:
            print(label, case["circulation"], case["stops"][2], case["stops"][-1])
