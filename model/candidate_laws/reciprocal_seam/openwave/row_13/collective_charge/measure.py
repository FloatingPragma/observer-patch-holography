"""Can a pair of local records certify an unobserved six-holder support?"""

from bisect import bisect_left
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json
from math import comb, factorial, lcm
from pathlib import Path
import sys

import networkx as nx
import numpy as np
import sympy as sp

from ...check_readings import check
from ..free_groups import measure as old
from ..colour_selection.study import matchings

HERE = Path(__file__).parent
PAIRS = [(0, 3), (1, 2)]
EPS = 0.01


def locate(m, prices, lower, ab):
    # At both openings require a weak pair. No restrictions on the six other sites.
    a, b = ab
    ps = [np.array([-3 * int(i in z) for i in range(80)], object) for z in lower]
    h = [int(x) for x in 2 * (ps[a] - ps[b]) @ m.exact]
    const = int(ps[a] @ m.exact @ ps[a] - ps[b] @ m.exact @ ps[b])
    table = defaultdict(list)
    for x, y, z in combinations(sorted(set(range(80)) - set(old.WEAK)), 3):
        table[h[x] + h[y] + h[z]].append((x, y, z))
    goals = defaultdict(list)
    for i, j in product(range(4), repeat=2):
        goals[prices[i] - prices[j] - const].append((i, j))
    hits = []
    sums = sorted(table)
    best = (10**40,)
    for target in goals:
        for u in sums:
            need = target - u
            ix = bisect_left(sums, need)
            match = ix < len(sums) and sums[ix] == need
            if match:
                hits.extend(
                    (k, x + y)
                    for x in table[u]
                    for y in table[need]
                    if x[-1] < y[0]
                    for k in goals[target]
                )
            # Relax overlap for the lower bound, check attainment afterwards.
            for j in (ix - 1, ix + int(match)):
                if 0 <= j < len(sums) and abs(sums[j] - need) < best[0]:
                    best = (abs(sums[j] - need), u, sums[j], target)
    assert hits == [(ab, tuple(sorted(old.TIPS)))]
    gap, u, v, tgt = best
    win = sorted(table[u][0] + table[v][0])
    assert len(set(win)) == 6
    return dict(
        output=list(ab),
        goals=len(goals),
        sums=len(sums),
        hits=[[list(k), list(y)] for k, y in hits],
        nearest=win,
        initial=list(goals[tgt][0]),
        mismatch=str(F(gap, 18 * m.den)),
    )


def allowance(C, A, idx, sign):
    # Square majorant from shared_phase, solved on 26 independent columns.
    corners = [round(float(6 * x)) for x in A]
    assert all(float(F(v, 6)) == x for v, x in zip(corners, A, strict=True))
    d = lcm(*corners)
    weights = [6 * d // v for v in corners]
    k = C @ np.diag(np.asarray(weights, dtype=object)) @ C.T
    U = C[:, :-1]
    h = sp.Matrix(U.T @ (36 * d * k - k @ k) @ U)
    v = sp.Matrix(3 * (U[idx[0]] + sign * U[idx[1]]))
    total = (v.T * (sp.Matrix(U.T @ U).inv() * v))[0] / 4 + (v.T * (h.inv() * v))[
        0
    ] * 36 * d * d
    return F(total / 36)


def readings(f, idx, P, E, n):
    alpha = 3 * f.write[:, idx].T
    R = f.phase**n
    z = (R - 1) * alpha
    phi = -n * (9 * P.diagonal() + 6 * E) / 108 + abs(alpha) ** 2 @ R.imag
    mix = -n * P[0, 1] / 6 + 2 * (alpha[0] * alpha[1].conj()).real @ R.imag
    locked = []
    for sign in (1, -1):
        w = z[0] + sign * z[1]
        theta = phi[0] + sign * phi[1] + (mix if sign == 1 else 0)
        locked.append(np.exp(1j * theta - np.vdot(w, w) / 2))
    u, v = locked
    obs = [(u + v).real / 2, (u - v).imag / 2, (u + v).imag / 2, (v - u).real / 2]
    return dict(
        count=n, products=list(map(float, obs)), moduli=list(map(float, np.abs(locked)))
    )


def assignments(g, tips):
    valid = []
    for rule in matchings(range(6)):
        pairs = [[tips[i], tips[j]] for i, j in rule]
        _, ans = old.fits(g, pairs, range(80))
        valid.extend(
            sorted([[w, *p] for w, p in zip(z, pairs, strict=True)]) for z in ans
        )
    return valid


def run(mounted=False):
    raw = (old.HERE / "result.json").read_bytes()
    prev = json.loads(raw)
    src = old.p.old.source
    t, C, A, D, _, sha = src.chart(1, mounted)
    assert prev["archive_sha256"] == sha and prev["manifest_sha256"] == src.PINS[0]
    g = nx.Graph(t.seams)
    C, D = C.toarray().astype(int), D.toarray().astype(int)
    m = old.src.Meter(g)
    f = old.src.loc.Field(C, A, t.seams, 1)
    q, stocks = old.strict(g, old.BIRTH, old.TIPS)
    tips = sorted(old.TIPS)
    lower = [
        sorted(i for i, v in enumerate(stocks[bits]) if v == 5) for bits in old.BITS
    ]
    prices = [old.p.price(m, old.p.readings(stocks[b])) for b in old.BITS]
    assert len(set(prices)) == 4 and [str(F(x, 18 * m.den)) for x in prices] == [
        r["price"] for r in prev["rows"]
    ]
    labels = assignments(g, tips)
    assert labels == [[[40, 41, 43], [44, 46, 47], [48, 51, 52]]]
    idx = [t.seams.index(z) for z in old.BIRTH]
    P = np.asarray((D[:, idx].T @ m.exact @ D[:, idx]) / m.den, float)
    E = np.asarray((D[:, idx].T @ m.exact @ q) / m.den, float)
    cases = []
    for ab, sign in zip(PAIRS, (1, -1), strict=True):
        info = locate(m, prices, lower, ab)
        x = allowance(C, A, idx, sign)
        # Cubic truncation is a lower bound on each measured magnitude.
        v = sum((-2 * x) ** k / factorial(k) for k in range(4))
        floor = int(v * 1000000) / 1e6
        info.update(
            majorant=str(x),
            fringe=floor,
            ideal=floor**2,
            noisy=(floor - 2.829 * EPS) ** 2,
        )
        cases.append(info)
    records = [readings(f, idx, P, E, r["count"]) for r in prev["signals"]]
    # An upper at 40 can move to 42 through 43 with no final electric write.
    losses = []
    for k, b in enumerate(old.BITS):
        x = stocks[b]
        if x[40] != 4:
            continue
        y = old.p.exchange(x, [(40, 43), (42, 43), (40, 43)])
        assert y[42] == 4 and y[40] == 0 and old.p.readings(x) == old.p.readings(y)
        parts = old.prior.components(g, y)
        assert parts == [3, 7]
        losses.append(k)
    # The same charged transfer on every arm, applied just before detection.
    bad = sorted((set(tips) - {46}) | {64})
    assert not assignments(g, bad)
    assert all(g.has_edge(46, 64) and x[64] == 0 for x in stocks.values())
    assert all(old.src.swap_term(x[46], x[64]).flux == -1 for x in stocks.values())
    return dict(
        **{
            k: prev[k] for k in ("archive_sha256", "manifest_sha256", "release", "seed")
        },
        prior_sha256=sha256(raw).hexdigest(),
        contacts=prev["birth"],
        lower=lower,
        source=dict(
            orders=2,
            coins=4,
            letters=4,
            per_word="1/4",
            colours="729/15625",
            direct="729/62500",
            settings=4,
        ),
        candidates=comb(76, 6),
        triples=comb(76, 3),
        assignments=labels,
        cases=cases,
        signals=records,
        per_product=EPS,
        controls=dict(
            split=[40, 43, 42],
            affected=losses,
            parts=[3, 7],
            joint=[0, 0],
            driven=[46, 64],
            driven_tips=bad,
            mark=[0, 0],
        ),
    )


if __name__ == "__main__":
    file = HERE / "result.json"
    r = run("--mounted" in sys.argv)
    if "--write" in sys.argv:
        file.write_text(json.dumps(r, indent=2) + "\n")
    check(r, json.loads(file.read_bytes()), {}, floats=1e-9)
    print(r["cases"], r["signals"])
