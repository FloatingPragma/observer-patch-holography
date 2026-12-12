"""A complete gradient-work reference on the 80-owner sphere."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import networkx as nx
import numpy as np
import sympy as sp

from ...row_04.quantum_flight import launch
from ...row_13.released_field import complete_sphere as sphere
from ..released_ranks import release as r

HERE = Path(__file__).resolve().parent
S = 10**8
PAD = F(1, 10**9)
MASKS = list(product(range(3), repeat=3))
KEYS = list(product(range(10), range(3), range(27)))
PATH = (7, 6, 9, 11, 10, 36, 39, 38, 77, 57)
PROBE = 78
CHOSEN = ((9, 1, 17), (9, 1, 4), (0, 1, 4))


def rounded(x):
    return r.scaled((x - PAD, x + PAD), 9)


def input_sphere(archive=None):
    f, _ = launch.complete()
    g = nx.Graph(f.edges)
    if archive:
        actual = sphere.enrollment(archive)
        assert set(actual.edges) == set(g.edges) or nx.utils.graphs_equal(actual, g)
    assert sorted(g) == list(range(80)) and len(g.edges) == 105
    # Prove omega>1 for all 26 moving modes.
    c = sp.Matrix(f.c.astype(int))
    a = sp.Matrix([round(x * 6) for x in f.area]) / 6
    assert all(abs(float(x) - y) < 1e-12 for x, y in zip(a, f.area))
    A = sp.diag(*a)
    L = c.T * c
    assert L * sp.ones(27, 1) == sp.zeros(27, 1)
    for t in [L - sp.Rational(11, 10) * A + a * a.T, 9 * A - L]:
        tri, d = t.LDLdecomposition(hermitian=False)
        assert t == tri * d * tri.T and min(d.diagonal()) > 0
    return g, sphere.Meter(g)


def word(key, p):
    h, i, j = key
    return r.template(MASKS[j], h, i, p)


def weight(duty):
    matrix, (v, *_), _ = r.folded(0, duty)
    u, _ = r.line(matrix, v, 1)
    total = sum(t * t for t in u)
    return {k: u[k[0] * 3 + k[1]] ** 2 / (total * 27) for k in KEYS}


def records(p):
    return np.array([[r.Q[x] for x in word(k, p)] for k in KEYS], dtype=np.int64)


def paths(g):
    def extend(a):
        if len(a) == 10:
            if a[0] < a[-1]:
                yield a
            return
        for b in sorted(g[a[-1]]):
            if b not in a:
                yield from extend(a + (b,))

    return np.array([p for v in sorted(g) for p in extend((v,))])


def costs(A, meter, weights, p):
    # Contract 11 x 11 moments once. Both grids use nearest integers.
    q = records(p).astype(object)
    W = np.array([weights[k] for k in KEYS])
    moment = (q.T * W) @ q / 18
    assert np.array_equal(moment[:10, :10], moment[9::-1, 9::-1])
    assert np.array_equal(moment[-1, :10], moment[-1, 9::-1])
    C = np.array([[round(t * S) for t in row] for row in moment], dtype=np.int64)
    G = meter.rounded
    assert int(abs(G).max()) < 6 * S and int(abs(C).max()) <= S // 2
    assert 121 * 6 * S * S // 2 < 2**63
    sub = G[A[:, :, None], A[:, None, :]]
    cost = (sub * C[None, :10, :10]).sum(axis=(1, 2))
    return cost[:, None] + 2 * C[-1, :10] @ G[A, :] + C[-1, -1] * np.diag(G)[None, :]


def survey(g, meter, weights):
    A = paths(g)
    assert len(A) == 6260
    distance = nx.floyd_warshall_numpy(g, nodelist=range(80))[A, :].min(axis=1)
    near = distance >= 2
    N, P = (costs(A, meter, weights, p) for p in (0, 1))
    error = 500 * S

    def select(C, total=False):
        z = np.where(near, C, 2**61)
        i, j = np.unravel_index(z.argmin(), z.shape)
        lo = int(z[i, j])
        alt = np.partition(z.ravel(), 1)[1]
        if total:
            assert int(alt) - lo > 4 * error
            assert tuple(A[i]) == PATH and j == PROBE
        return [*map(int, A[i]), int(j)], lo, int(alt)

    # Scores are far below the sentinel and summing two is safe.
    assert 0 < N.min() <= N.max() < 10 * S * S and 0 < P.min() <= P.max() < 10 * S * S
    assert np.all(N == N[:, [0]])
    a = select(N + P, True)
    b = select(np.maximum(N, P), True)
    i = int(np.flatnonzero((A == PATH).all(axis=1))[0])
    peers = [int(j) for j in np.argsort(P[i]) if near[i, j]]
    assert peers[0] == PROBE and (P[i, peers[1]] - P[i, PROBE]) > 2 * error
    assert (P[i, peers[2]] - P[i, peers[1]]) > 2 * error
    gap = (N - P)[near]
    assert (N - P)[distance >= 3].max() < -2 * error
    return dict(
        unoriented=int(near.sum()),
        sum_best_second_x1e16=a[1:],
        peak_best_second_x1e16=b[1:],
        next_probe=peers[1],
        separate_minima_x1e16=[select(C)[1] for C in (N, P)],
        positive_at_least=int((gap > 2 * error).sum()),
        negative_at_least=int((gap < -2 * error).sum()),
        gap_at_three_max_x1e16=int((N - P)[distance >= 3].max()),
    )


def table(meter, probe):
    sites = list(PATH) + [probe]
    g = meter.exact[np.ix_(sites, sites)]
    out = []
    for p in (0, 1):
        q = records(p).astype(object)
        prices = ((q @ g) * q).sum(axis=1)
        out.append(dict(zip(KEYS, map(int, prices))))
    return out


def means(meter, probe, weights):
    n, p = table(meter, probe)
    d = 18 * meter.den
    a, b = (sum(z[k] * w for k, w in weights.items()) / d for z in [n, p])
    return dict(
        probe=probe,
        N_x1e9=rounded(a),
        P_x1e9=rounded(b),
        gain_x1e9=rounded(a - b),
        gain_probability_x1e9=rounded(
            sum(w for k, w in weights.items() if n[k] > p[k])
        ),
    )


def shells(g, weights):
    D = dict(nx.all_pairs_shortest_path_length(g))
    out = [F(0)] * 6
    for k, t in zip(KEYS, records(0)):
        h = k[0]
        x = PATH[4 + (h <= 4)]
        assert [D[x][y] for y in PATH] == [abs(i - PATH.index(x)) for i in range(10)]
        for y, q in zip(PATH, t[:10]):
            out[D[x][y]] += weights[k] * int(q) / 3
    assert min(out[:2]) > 0 and max(out[2:]) < 0 and sum(out) == 0
    return [rounded(x) for x in out]


def transposition(path):
    edges = list(zip(path, path[1:]))
    return edges + edges[-2::-1]


def route(k):
    h, i, j = k
    occupied = PATH[:h] + PATH[h + 1 :]
    weak = [occupied[3 * x + m] for x, m in enumerate(MASKS[j])]
    first, last = [v for x, v in enumerate(weak) if x != i]

    def segment(a, b):
        x, y = map(PATH.index, (a, b))
        return PATH[x : y + 1] if x <= y else PATH[y : x + 1][::-1]

    return transposition(segment(weak[i], first)) + transposition(
        segment(last, 6) + (20, 78)
    )


def translate(g, k):
    stock = dict(zip(PATH + (PROBE,), word(k, 0)))
    stock[20] = 0
    writes = {}
    for a, b in route(k):
        assert g.has_edge(a, b)
        gate = r.gate.swap_term(stock[a], stock[b])
        stock[a], stock[b] = gate.left, gate.right
        key = min(a, b), max(a, b)
        writes[key] = writes.get(key, 0) + (1 if a < b else -1) * gate.flux
    assert tuple(stock[x] for x in PATH + (PROBE,)) == word(k, 1) and stock[20] == 0
    return writes


def pulses(g, delta, weights, d):
    # Sign convention: the idle arm ends in P, the booked arm maps N to P.
    f, _ = launch.complete()
    impulses = np.array(
        [[w.get(e, 0) for e in f.edges] for w in (translate(g, k) for k in KEYS)]
    )
    D = np.zeros((80, 105), int)
    for j, (a, b) in enumerate(f.edges):
        D[a, j], D[b, j] = 1, -1
    expected = np.zeros((len(KEYS), 80), int)
    expected[:, list(PATH) + [PROBE]] = records(1) - records(0)
    assert np.array_equal(impulses @ D.T, expected)
    square = np.sum(impulses**2, axis=1)
    # A matched N and P gradient have identical transverse vacuum.
    visibility = np.exp(-np.sum(abs(impulses @ f.write.T) ** 2, axis=1) / 2)
    assert np.all(visibility + 1e-12 >= np.exp(-square / 72))
    prob = np.array([float(weights[k]) for k in KEYS])
    rate = np.array([-delta[k] / (6 * d) for k in KEYS])

    def counters(n):
        z = visibility * np.exp(1j * n * rate)
        # Conditional on one h,i,weak placement. Sum its 48 final colour words.
        return np.rint((1 + np.stack([z.real, z.imag], axis=1)) * 10**10 / 2).astype(
            int
        )

    z = []
    lines = {k: [] for k in CHOSEN}
    for n in (0, 1, 11):
        bank = counters(n)
        for k in CHOSEN:
            lines[k].append(bank[KEYS.index(k)].tolist())
        a, b = (2 * bank / 10**10 - 1).T
        z.append((a + 1j * b) / np.hypot(a, b))
    mismatch = max(abs(z[2] / z[0] - (z[1] / z[0]) ** 11))
    gain = -6 * np.angle(z[1] / z[0]) @ prob
    assert mismatch < 1e-7 and abs(gain + 6 * rate @ prob) < 1e-8
    return dict(
        largest_translation_square=int(max(square)),
        conditional_plus_x1e10=list(lines.values()),
        phase_gain_x1e9=round(gain * 1e9),
        held_complex_error_below=1e-7,
    )


def cell(g, meter, weights):
    from . import supply

    n, p = table(meter, PROBE)
    d = 18 * meter.den
    delta = {k: n[k] - p[k] for k in KEYS}
    assert max(map(abs, delta.values())) < d
    return dict(
        denominator=d,
        clock=pulses(g, delta, weights, d),
        gain_numerators=[min(delta.values()), max(delta.values())],
        battery=supply.check(weights, delta, d),
    )


def run(archive=None):
    r.quiet()
    g, meter = input_sphere(archive)
    m = r.app.check()
    w = weight(2)
    meta = dict(
        release=m["release"],
        level1_manifest_sha256=sphere.MANIFESTS["level1"],
        index_sha256=launch.PIN,
        source_manifest_sha256=m["manifest_sha256"],
        design_sha256=sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
        path=PATH,
        probe=PROBE,
    )
    result = []
    for duty in (2, 1):
        weights = weight(duty)
        scan = survey(g, meter, weights)
        result.append(
            dict(
                duty_x2=duty,
                survey=scan,
                N_shells_x1e9=shells(g, weights),
                prices=[means(meter, j, weights) for j in (PROBE, scan["next_probe"])],
            )
        )
    return dict(**meta, preparations=result, transfer=cell(g, meter, w))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    cli = argparse.ArgumentParser()
    cli.add_argument("--archive", type=Path)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    output = json.dumps(run(args.archive), indent=2) + "\n"
    path = HERE / "receipt.json"
    if args.write:
        path.write_text(output)
    assert path.read_text() == output
    print("Separated work, all placements and coherent meter checked.")
