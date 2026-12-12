"""Measure three stationary charge prices and three cross prices by local bills."""

from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import product
import json
from math import comb, lcm
from pathlib import Path

import numpy as np

from ....electric import repair_terms, swap_term
from ..equal_visit import acquire
from ..released_memory.measure import chart_bounds

HERE = Path(__file__).parent
FILE = HERE / "calibration.json"
PRIOR = HERE / "result.json"
N, STEP, U = 80, 4, 10**12


def histories():
    # The private coin is summed before taking any location signs.
    states = {}
    for t in repair_terms(6, 0):
        assert t.flux in (0, 3)
        sign = 1 - 2 * t.flux // 3
        assert swap_term(t.left, t.right).flux == 3 * sign
        states[sign] = states.get(sign, 0) + F(t.amplitude**2)
    assert states == {1: F(1, 2), -1: F(1, 2)}
    return list(product((1, -1), repeat=3))


def projected(C, corners, indices, signs):
    """Exact signed seam and face recurrence on the eight equally likely releases."""
    # Common integer denominator s. Flux is area times the magnetic mean.
    L = lcm(*map(int, corners))
    scale = 3 * L
    rate = [L // int(k) for k in corners]
    contact = [
        [(int(j), int(C[i, j])) for j in np.flatnonzero(C[i])] for i in range(len(C))
    ]
    face = [
        [(int(i), int(C[i, j])) for i in np.flatnonzero(C[:, j])]
        for j in range(len(corners))
    ]
    result = []
    for word in signs:
        E = [0] * len(C)
        for j, v in zip(indices, word, strict=True):
            E[j] = 3 * (1 - v) // 2
        flux = [0] * len(corners)
        total = [0, 0, 0]
        s = 1
        for n in range(N * STEP + 1):
            if n % STEP == 0:
                # V=E-C(Flux/corners). Terminal field work is 1/2+sign*V/3.
                for k, j in enumerate(indices):
                    v = L * E[j] - sum(b * rate[r] * flux[r] for r, b in contact[j])
                    total[k] = total[k] * scale**STEP + comb(N, n // STEP) * v
            if n == STEP * N:
                break
            three = [
                3 * u - sum(b * E[i] for i, b in face[r]) for r, u in enumerate(flux)
            ]
            weighted = [2 * a * y for a, y in zip(rate, three, strict=True)]
            E = [
                scale * y + sum(b * weighted[r] for r, b in contact[i])
                for i, y in enumerate(E)
            ]
            flux = [L * y for y in three]
            s *= scale
        result.append(
            [
                F(1, 2) + v * F(y, 3 * L * s * 2**N)
                for v, y in zip(word, total, strict=True)
            ]
        )
    return result


def report(words, bills):
    """A receiver j and at most one other i. Bins are per attempt, with no selection."""
    banks = []
    for j in range(3):
        for i in range(3):
            bins = [0] * 4
            for w, q in zip(words, bills, strict=True):
                z = (2 if w[i] < 0 else 0) + (1 if w[j] < 0 else 0)
                bins[z] += (q[j] - F(1, 2)) / 8
            banks.append([i, j, *[round(U * x) for x in bins]])
    G = [[0] * 3 for _ in range(3)]
    b = [0] * 3
    for i, j, a, c, d, e in banks:
        G[i][j] = -2 * (a - c - d + e)
        if i == j:
            b[j] = a - e
    h = [b[j] - sum(G[i][j] for i in range(3) if i != j) // 2 for j in range(3)]
    return G, h, banks


def run(mounted=False):
    prior = json.loads(PRIOR.read_bytes())
    t, c, area, _, sites, sha = acquire.chart(1, mounted)
    assert (
        sha == prior["archive_sha256"] and prior["manifest_sha256"] == acquire.PINS[0]
    )
    assert all(v == 1 for v in sites.values())
    keys = list(map(list, sites))
    assert keys == prior["ordinary"]["sites"] == [[1, 3], [10, 11], [25, 66]]
    idx = [t.seams.index(tuple(k)) for k in keys]
    corners = np.rint(6 * area).astype(int)
    assert np.array_equal(area, corners / 6)
    C = c.toarray().astype(int)
    pivots, _ = chart_bounds(C, corners, idx)
    words = histories()
    costs = projected(C, corners, idx, words)
    G, h, banks = report(words, costs)
    immediate, _, _ = report(words, [[F(v, 2) for v in w] for w in words])
    assert immediate == (U * np.eye(3, dtype=int)).tolist()
    leakage = F(127, 162) ** N
    assert leakage < F(35, 10**10)
    # At most 4 bill bins, including their rounding and the experimental allowance.
    read_error = F(1, 2 * U) + F(1, 10**10)
    assert leakage + 8 * read_error < F(1, 10**8)
    assert leakage / 2 + 10 * read_error < F(1, 10**8)
    return dict(
        release=prior["release"],
        manifest_sha256=prior["manifest_sha256"],
        archive_sha256=sha,
        prior_sha256=acquire.digest(PRIOR),
        seed=2026120113,
        level=1,
        unit=U,
        sites=keys,
        indices=idx,
        flips=N,
        stride=STEP,
        pivots=pivots,
        bin_error=100,
        price_error=10000,
        banks=banks,
        G=G,
        h=h,
        immediate=immediate,
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--mounted", action="store_true")
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    d = run(args.mounted)
    if args.write:
        FILE.write_text(json.dumps(d, indent=2) + "\n")
    assert d == json.loads(FILE.read_bytes())
    print(d["G"], d["h"])
