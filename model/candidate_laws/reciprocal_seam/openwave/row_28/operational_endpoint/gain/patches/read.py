"""All level-two patch fractions versus normal clocks on two measured electric lines."""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import acos, gcd, isqrt, lcm
from pathlib import Path
import sys

import networkx as nx
import numpy as np
import sympy as sp

from ......electric import CHARGE_THIRDS, swap_term
from .. import lines, read as gain
from ... import read as loop

OUT = Path(__file__).with_name("record.json")
N = 960
P = 65521
# Retrospective connected cuts. These fit the two closest target shares.
RATIONAL = [
    *range(1, 15),
    28,
    30,
    31,
    32,
    *range(34, 37),
    *range(38, 48),
    50,
    65,
    66,
    67,
    71,
    72,
    73,
    *range(87, 92),
]


def phase_relations(pol):
    """Frobenius orbits on t=lambda/9 and signs on z+1/z=2-t."""
    x = sp.Symbol("x")
    f = sp.Poly([int(z) for z in pol[::-1]], x).primitive()[1]
    trace = Q(-int(f.nth(92)), int(f.LC()))
    assert trace.denominator > 1
    possible = set(range(1, 94))
    orbits = {}
    for p in (31, 47, 53):
        fp = f.set_modulus(p)
        assert fp.degree() == 93
        factors = fp.factor_list()[1]
        sizes = {0}
        rows = []
        for part, mult in factors:
            assert mult == 1 and part.LC() == 1
            s = pow(int(part.eval(0) * part.eval(4)), (p - 1) // 2, p)
            assert s in (1, p - 1)
            d = part.degree()
            rows.append([d, 1 if s == 1 else -1])
            sizes |= {i + d for i in sizes}
        rows.sort()
        orbits[str(p)] = rows
        if p != 53:
            possible &= sizes
    assert possible == {93}
    assert [d for d, _ in orbits["31"]] == [3, 13, 34, 43]
    assert orbits["53"] == [[25, 1], [34, -1], [34, 1]]
    return dict(trace=trace, factors=orbits)


def spectrum(c):
    # Integral chart operator D K/9 on the face side and its cosine recurrence.
    n = len(c.areas)
    d = 9 * lcm(*(a.numerator for a in c.areas))
    t = [int(d / (9 * a)) for a in c.areas]
    gram = sp.Matrix(
        n, n, lambda i, j: sum(v * c.curl[j].get(e, 0) for e, v in c.curl[i].items())
    )
    matrix = gram * sp.diag(*t)
    coeff = list(map(int, matrix.charpoly().all_coeffs()))
    assert len(coeff) == 95 and coeff[-1] == 0 and coeff[-2] != 0
    polynomial = [Q(v * d**i) for i, v in enumerate(reversed(coeff[:-1]))]

    def value(x):
        # Eigenvalues of matrix are d*lambda/9.
        u, v = d * x.numerator, 9 * x.denominator
        y, s = 1, 1
        for a in coeff[1:-1]:
            s *= v
            y = u * y + a * s
        return y

    roots = []
    a = np.sqrt(np.asarray(c.areas, dtype=float))
    prev = 0
    for y in np.linalg.eigvalsh(np.asarray(gram, dtype=float) / a / a[:, None])[1:]:
        j = round(float(y) * 10**12)
        lo, hi = Q(j - 1, 10**12), Q(j + 1, 10**12)
        assert prev < lo < hi < 9 and value(lo) * value(hi) < 0
        prev = hi
        k = round(acos(1 - float(y) / 18) * 10**10)
        left, right = Q(k - 1, 10**10), Q(k + 1, 10**10)
        assert lines.phase_map(left)[1] < lo and hi < lines.phase_map(right)[0]
        roots.append((left, right))
    assert len(roots) == 93
    # Check every alias of each individual line, allowing reversal of phase.
    assert sp.isprime(P) and gcd(2 * d, P) == 1
    cosine = np.eye(n, dtype=np.int64) - np.asarray(
        matrix.applyfunc(lambda v: int(v) % P), dtype=np.int64
    ) * pow(2 * d, -1, P)
    cosine %= P

    degrees = alias_degrees(cosine)
    assert degrees == [0] * 7
    return d, t, polynomial, roots, degrees


def alias_degrees(cosine):
    """Possible j/8 coincidences, after deleting one constant mode."""
    n = len(cosine)
    assert n <= 94 and cosine.min() >= 0 and cosine.max() < P
    ts = [np.eye(n, dtype=np.int64), cosine]
    for _ in range(2, 9):
        ts.append((2 * cosine @ ts[-1] - ts[-2]) % P)
    x = sp.Symbol("x")
    constant = sp.Poly(x - 1, x, modulus=P)
    polys = [None] + [
        sp.Poly(sp.Matrix(m).charpoly(x).all_coeffs(), x, modulus=P).exquo(constant)
        for m in ts[1:]
    ]
    degrees = [
        polys[8 // gcd(8, j)].gcd(polys[j // gcd(8, j)]).degree() for j in range(1, 8)
    ]
    return degrees


def nearest(roots):
    # An ordered ratio below unity sits in one complementary-corner bin.
    rational = {k for k in range(1, N) if not lines.nonsquare(Q(N - k, N))}
    assert rational == {N - 15 * i * i for i in range(1, 8)}
    records = []
    for i, (a, b) in enumerate(roots):
        for j, (c, d) in enumerate(roots):
            if i >= j:
                continue
            lo, hi = a / d, b / c
            k = int(N * (1 - hi**2))
            assert 0 <= k < N and N * (1 - lo**2) < k + 1
            for patch in {k, k + 1} | rational:
                if not 0 < patch < N:
                    continue
                q = Q(N - patch, N)
                s = isqrt(q.numerator * 10**28 // q.denominator)
                left, right = Q(s, 10**14), Q(s + 1, 10**14)
                assert hi < left or lo > right
                records.append(
                    (
                        max(lo - right, left - hi),
                        max(hi - left, right - lo),
                        patch,
                        i,
                        j,
                        lo,
                        hi,
                    )
                )

    def best(rows):
        a, b, k, i, j, lo, hi = sorted(rows)[0]
        assert b < sorted(rows)[1][0]
        return dict(
            corners=k, lines=[i + 1, j + 1], ratio_bounds=[lo, hi], gap_bounds=[a, b]
        )

    return best(records), best([r for r in records if r[2] in rational])


def launch(c, subset):
    sides = [sum(sign for f, sign in row if f in subset) for row in c.sides]
    assert set(sides) == {-1, 0, 1}
    edges = [(a, b)[::v] for (a, b), v in zip(c.seams, sides, strict=True) if v]
    chain = dict(edges)
    assert len(chain) == len(edges) and set(chain) == set(chain.values())
    ring = [min(chain)]
    while chain[ring[-1]] != ring[0]:
        ring.append(chain[ring[-1]])
    assert len(ring) == len(edges)
    graph = nx.Graph(c.seams)
    holders = sorted(set(c.owners) - set(ring))[:3]
    stocks = dict.fromkeys(c.owners, 4)
    stocks[ring[0]] = 5
    flux = Counter()
    for label, v in enumerate(holders, 1):
        stocks[v] = label
        path = nx.shortest_path(graph, v, ring[0])
        for a, b in zip(path, path[1:]):
            flux[min(a, b), max(a, b)] += 1 if a < b else -1
    balance = Counter()
    for (a, b), z in flux.items():
        balance[a] += z
        balance[b] -= z
    assert all(balance[v] == CHARGE_THIRDS[t] for v, t in stocks.items())
    opening = stocks.copy()
    base = flux.copy()
    for a in ring:
        b = chain[a]
        side = min(a, b), max(a, b)
        sign = 1 if a < b else -1
        term = swap_term(stocks[a], stocks[b], sign * flux[side])
        stocks[a], stocks[b] = term.left, term.right
        flux[side] = sign * term.flux
    assert stocks == opening and all(
        flux[e] - base[e] == 3 * v for e, v in zip(c.seams, sides, strict=True)
    )
    return sides, ring, holders


def rank(values, pol):
    moments = loop.moments(values)
    # Annihilator verified on rim, final held moment checked on individual seam.
    assert len(moments) == 187 and len(pol) == 94
    assert sum(z * c for z, c in zip(moments[93:], pol, strict=True)) == 0
    # The determinant need only be nonzero modulo one good prime.
    m = np.array(
        [(z.numerator * pow(z.denominator, -1, P)) % P for z in moments], dtype=np.int64
    )
    a = np.stack([m[i : i + 93] for i in range(93)])
    for k in range(93):
        pivot = k + np.flatnonzero(a[k:, k])[0]
        a[[k, pivot]] = a[[pivot, k]]
        a[k] = a[k] * pow(int(a[k, k]), -1, P) % P
        a[k + 1 :] = (a[k + 1 :] - a[k + 1 :, k, None] * a[k]) % P
    return 93


def signal(c, subset, d, t, pol):
    x, ring, holders = launch(c, subset)
    assert len(set(subset)) == len(subset)
    cur = list(x)
    last = None
    denom = 1
    two = [[], []]
    total = []
    for _ in range(187):
        for seq, j in zip(two, [0, -1], strict=True):
            seq.append(Q(cur[j], denom))
        total.append(Q(sum(i * j for i, j in zip(x, cur, strict=True)), denom))
        nxt = [
            (2 * d * v - d * d * last[i] if last else d * v) for i, v in enumerate(cur)
        ]
        for col, m in zip(c.curl, t, strict=True):
            y = m * sum(v * cur[i] for i, v in col.items())
            for i, v in col.items():
                nxt[i] -= y * v
        last, cur = cur, nxt
        denom *= d
    a = sum(c.areas[i] for i in subset)
    J = loop.check(total, pol)
    assert J == a * (1 - a / 160)
    return dict(
        faces=subset,
        ring=ring,
        spectators=holders,
        corners=int(6 * a),
        J=J,
        gain_squared=J / a,
        traces=[
            dict(
                seam=c.seams[j],
                rank=rank(seq, pol),
                first=seq[:4],
                sha256=sha256(" ".join(map(str, seq)).encode()).hexdigest(),
            )
            for j, seq in zip([0, -1], two, strict=True)
        ],
    )


def run():
    small = gain.load(gain.OLD / "record.json", gain.SMALL)
    assert (
        sha256((loop.RUNS / "manifest.json").read_bytes()).hexdigest()
        == small["manifest"]
    )
    assert (
        sha256(
            (loop.RUNS / f"level2-seed{loop.charts.SEED}.npz").read_bytes()
        ).hexdigest()
        == small["archive"]
    )
    g, r, e = loop.charts.archive(2)
    c = loop.charts.sphere_chart("observer 0", "registered", g, r, e)
    assert 6 * sum(c.areas) == N
    d, t, pol, roots, degrees = spectrum(c)
    all_best, rat_best = nearest(roots)
    assert rat_best["gap_bounds"][1] < Q(1, 10000)
    assert all_best["gap_bounds"][1] < Q(1, 10000)
    assert Q(N - 1, N) < (1 - Q(1, 10000)) ** 2
    experiments = [signal(c, group, d, t, pol) for group in (RATIONAL, [8])]
    assert experiments[0]["corners"] == rat_best["corners"]
    assert experiments[1]["corners"] == all_best["corners"]
    return dict(
        release=small["release"],
        manifest=small["manifest"],
        archive=small["archive"],
        corner_total=N,
        prime=P,
        common_degrees=degrees,
        phases=phase_relations(pol),
        closest=all_best,
        closest_rational=rat_best,
        experiments=experiments,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    payload = json.dumps(run(), default=str, indent=2) + "\n"
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(payload)
    else:
        assert OUT.read_text() == payload
