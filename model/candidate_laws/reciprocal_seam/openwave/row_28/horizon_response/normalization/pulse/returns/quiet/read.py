"""A terminal group of listeners. No gate is applied before the front."""

from fractions import Fraction as Q
from pathlib import Path
import json
import mpmath as mp
import networkx as nx
import numpy as np

from ..flight import read as flight

G = flight.G
HERE = Path(__file__).resolve().parent
SCALE = 10**82
GRID = 10**64
REPORT = 10**20


def grid(x, scale):
    return np.array(
        [[int(mp.nint(x[i, j] * scale)) for j in range(x.cols)] for i in range(x.rows)],
        dtype=object,
    )


def norm(x):
    return max(np.sum(np.abs(x), axis=1))


def root(g):
    # The proposed square root is checked using only integer arithmetic.
    values, basis = mp.eigsy(mp.matrix(g.tolist()))
    w = grid(
        basis * mp.diag([mp.sqrt(x - x * x / 36) for x in values]) * basis.T, SCALE
    )
    assert (w == w.T).all() and min(2 * np.diag(w) - abs(w).sum(axis=1)) > SCALE
    assert norm(36 * w @ w - SCALE**2 * (36 * g - g @ g)) < 36 * SCALE**2 // 10**79
    return w


def patch(inc, edges, n):
    # Include the whole component outside the first n-1 affected face layers.
    c = inc.astype(np.int64)
    dist = nx.single_source_shortest_path_length(nx.from_numpy_array(abs(c @ c.T)), 71)
    fdist = nx.multi_source_dijkstra_path_length(
        nx.from_numpy_array(abs(c.T @ c)), set(np.flatnonzero(c[71])), weight=None
    )
    active = sorted(map(int, fdist))
    faces = [f for f in active if fdist[f] + 1 >= n]
    listeners = []
    for f in faces:
        choices = []
        for j in map(int, np.flatnonzero(c[:, f])):
            if j in G.SOURCES or np.count_nonzero(c[j]) != 1:
                continue
            for x in edges[j]:
                if min(dist.get(k, 100) for k, e in enumerate(edges) if x in e) >= n:
                    choices.append((j, x))
        j, x = min(choices, key=lambda z: (z[1] not in (1597173411, 1597173328), z))
        listeners.append([f, j, x])
    assert (
        [6, 51, 1597173411] in listeners if n == 2 else [0, 1, 1597173328] in listeners
    )
    return active, faces, listeners


def response(c, listener, aperture, source, sign, n):
    # q and p are in units of 9^(-t), changes only.
    g = c.T @ c
    q = np.zeros(len(g), dtype=object)
    p = q.copy()
    for t in range(1, n + 1):
        p = 9 * p - 3 * (g @ q + 9 ** (t - 1) * sign * c[source])
        assert all(i % 3 == 0 for i in p)
        q = 9 * q + p // 3
        if source == 71:
            assert (any(q[aperture]) or any(p[aperture])) == (t == n)
            if t == n:
                assert all(p[aperture] == 3 * q[aperture])
                assert Q(c[listener[1], listener[0]] * q[listener[0]], 9**t) == (
                    -Q(1, 27) if t == 2 else Q(1, 243)
                )
        yield q[aperture] * 9 ** (n - t), p[aperture] * 9 ** (n - t)


def return_to_source(c, S, n, signal):
    # Export each accessible mode to memory, replacing its two means by zero.
    q, p = signal
    x = np.zeros(c.shape[1], dtype=object)
    b = x.copy()
    x[S] = -q
    b[S] = -p // 3
    e = c @ x
    shifts = []
    for k in range(n):
        shifts.append(Q(e[71], 9 ** (n + k)))
        b = 9 * b - c.T @ e
        e = 9 * e + c @ b
    assert not any(shifts[:-1])
    assert shifts[-1] == (-Q(4, 243) if n == 2 else -Q(1, 2187))
    return [str(x) for x in shifts]


def bound(w, g, S, H, signals, reject, n):
    # All complex entries of approximate Z=G/6+iW are scaled by 6*SCALE.
    a = 6 * SCALE * 9**n
    rr = g[np.ix_(S, S)] * SCALE
    ii = 6 * w[np.ix_(S, S)]
    rows_r = list(g[np.ix_(H, S)] * (a // 6))
    rows_i = list(w[np.ix_(H, S)] * (a // SCALE))

    def response(q, p):
        return (6 * SCALE * p - rr @ q, -ii @ q)

    for j in reject:
        for q, p in signals[j]:
            if not (any(q) or any(p)):
                continue
            r, i = response(q, p)
            rows_r.append(r)
            rows_i.append(i)
    r, i = response(*signals[71][-1])
    # KKT equations on the complex coefficient vector and its multipliers.
    m = len(rows_r)
    z = np.zeros((m, m), dtype=object)
    br, bi = map(np.array, (rows_r, rows_i))
    D = ii * 9**n
    A = np.block([[D, br.T], [br, z]])
    B = np.block([[0 * D, -bi.T], [bi, z]])
    sh = np.zeros(m, dtype=object)
    rhs = np.concatenate([r, sh, -i, sh])
    assert max(abs(rhs)) <= a * 10 and len(rhs) <= 80
    M = np.block([[A, -B], [B, A]])
    assert (M == M.T).all()
    # Propose an inverse once, then validate against the real form by integer products.
    Y = mp.inverse(mp.matrix(A.tolist()) + mp.j * mp.matrix(B.tolist())) * a
    cr, ci = grid(Y.apply(mp.re), GRID), grid(Y.apply(mp.im), GRID)
    X = np.block([[cr, -ci], [ci, cr]])
    assert norm(X) < 10**16 * GRID
    assert norm(M @ X - a * GRID * np.eye(len(M), dtype=object)) < a * GRID // 10**54
    value = Q(rhs @ X @ rhs, 36 * a * a * GRID)
    # One extra unit covers the interval enclosure of both b and the inverse.
    assert 0 < value < Q(1, 100)
    lo = value - Q(1, 10**30)
    hi = value + Q(1, 10**30)
    lower = lo - lo**2 / 2 + lo**3 / 6 - lo**4 / 24
    upper = hi - hi**2 / 2 + hi**3 / 6
    return dict(
        constraints=m,
        dimension=len(S) - m,
        probability=[int(REPORT * lower), int(REPORT * upper) + 1],
    )


def record():
    ref = json.loads((flight.HERE / "record.json").read_bytes())
    edges, _, inc = G.setup()
    catalog = json.loads(G.ray.marker.CAT.read_bytes())
    assert catalog["manifest_sha256"] == ref["manifest"]
    assert (
        G.ray.marker.digest(G.ray.marker.FIELD / "manifest.json") == ref["chart_sha256"]
    )
    src = json.loads(G.ray.MODES.read_bytes())["sharp"]["strict_seams"]
    c = inc.astype(object)
    g = c.T @ c
    items = []
    with mp.workdps(120):
        w = root(g)
        for n in (2, 3):
            active, S, listeners = patch(inc, edges, n)
            H = sorted(set(active) - set(S))
            assert len(active) == 26 and len(S) == (24 if n == 2 else 19)
            goal = 6 if n == 2 else 0
            station = next(x for x in listeners if x[0] == goal)
            signals = {
                s["edge"]: list(response(c, station, S, s["edge"], s["nonzero"], n))
                for s in src
            }
            others = [i for i in G.SOURCES if i != 71]
            assert not any(any(x) or any(y) for j in (7, 31) for x, y in signals[j])
            assert all(
                max(abs(v)) <= 9**n * 10
                for sig in signals.values()
                for pair in sig
                for v in pair
            )
            shifts = return_to_source(c, S, n, signals[71][-1])
            cases = []
            for reject in ([], [114, 130], others):
                cases.append(
                    dict(cancel=reject, **bound(w, g, S, H, signals, reject, n))
                )
            items.append(
                dict(
                    age=n,
                    lead=station,
                    listeners=listeners,
                    rows=cases,
                    export_reaction=shifts,
                )
            )
    return dict(
        release=ref["release"],
        run=ref["run"],
        manifest=ref["manifest"],
        chart_sha256=ref["chart_sha256"],
        probability_scale=REPORT,
        stations=items,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(record(), indent=2))
