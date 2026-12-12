"""Recover a hidden directed launch with unannounced balancing placements."""

from pathlib import Path
from itertools import combinations
from math import ceil, log, exp, sqrt, lcm
import argparse
from math import erfc
import json
import numpy as np
from scipy.spatial import cKDTree
import sympy as sp
from ..equal_visit import acquire as src
from ..local_flight import local
from ..source_resolve import resolve

HERE = Path(__file__).resolve().parent
PATH = resolve.CHAIN
ROUTES = list(zip(PATH[:-1], PATH[1:], strict=True))
READ = [local.PAIR, (4, 7), (1, 18), (1, 25)]
UNIT = 10**12


def currents(D):
    # Ground the last vertex for an independent solution for every observer.
    B = sp.Matrix(D.toarray()[:-1].astype(int))
    A = B.T * (B * B.T).inv()
    den = lcm(*(int(x.q) for x in A))
    arr = np.array(
        [[int(x * den) for x in row] + [0] for row in A.tolist()], dtype=object
    )
    return den, arr


def menus(closed, t, den, exact):
    ports = [t.seams.index(k) for k in READ]
    grid = np.array(exact[ports] * UNIT // den, dtype=np.int64)
    banks = []
    for x, y in ROUTES:
        guards = np.array(
            list(combinations([v for v in range(80) if v not in (x, y)], 3))
        )
        v = grid[:, guards].sum(axis=2).T - 3 * grid[:, x]
        w = exact[ports[0], guards].sum(axis=1) - 3 * exact[ports[0], x]
        assert np.max(np.abs(v)) < 4 * UNIT
        banks.append((guards, v, w))
    # Exact remote coincidences. For each pair mark every additional port
    # on which the two signatures still agree.
    ties = []
    witnesses = []
    for i, j in combinations(range(3), 2):
        g, u, p = banks[i]
        h, v, q = banks[j]
        s = np.argsort(q)
        lo = np.searchsorted(q[s], p)
        hi = np.searchsorted(q[s], p, side="right")
        for k in np.flatnonzero(lo < hi):
            for target in s[lo[k] : hi[k]]:
                diff = (
                    exact[:, g[k]].sum(axis=1)
                    - exact[:, h[target]].sum(axis=1)
                    - 3 * (exact[:, PATH[i]] - exact[:, PATH[j]])
                )
                ties.append(diff == 0)
                witnesses.append([i, j, g[k].tolist(), h[target].tolist()])
    A = np.array(ties, dtype=int)
    assert A[:, ports[0]].all()
    eligible = [
        i for i, k in enumerate(t.seams) if not set(k) <= set(PATH) and i != ports[0]
    ]
    both = A[:, eligible].T @ A[:, eligible]
    assert both.min() > 0
    outside = [i for i, k in enumerate(t.seams) if not set(k) & set(PATH)]
    ii = np.flatnonzero(A[:, outside].all(axis=1))
    assert len(ii)
    for i, j in combinations(range(3), 2):
        g, u, _ = banks[i]
        h, v, _ = banks[j]
        dist, k = cKDTree(u).query(v, p=np.inf, distance_upper_bound=UNIT, eps=0)
        target = int(dist.argmin())
        m = int(k[target])
        d = int(np.max(abs(u[m] - v[target])))
        assert d == dist[target] and d > 4_460_000_000
        closed.append(
            dict(
                routes=[i, j],
                guards=[g[m].tolist(), h[target].tolist()],
                readings=[u[m].tolist(), v[target].tolist()],
                gap_lower=d - 6,
            )
        )
    return dict(
        guards_each=len(g),
        ordered=6 * len(g),
        ties=len(A),
        eligible=len(eligible),
        best_two_ties=int(both.min()),
        fully_remote_ties=len(ii),
        remote_collision=witnesses[int(ii[0])],
    )


def odd(f):
    # Sharp calibration at the actual receiver. Use the local Gram matrix
    # and separately booked first-arm trace to find the common quadrature.
    e = f.edges.index(local.PAIR)
    G, J, cross = local.decode(*local.pulse_bank(f, e))
    W = np.linalg.inv(np.linalg.cholesky(G))
    trace = local.sharp(f, (0, 3), e)
    u, v = local.arms(f, (0, 3))
    d = (u - v) / np.linalg.norm(u - v)
    g = u - d * np.vdot(d, u)
    q = np.vdot(u, v)
    s = np.vdot(u, u).real
    overlap = (exp(-s) - np.exp(-q).real) / (exp(s) - np.exp(q).real)
    sign = exp(-0.5) * np.sin(2 * np.linalg.norm(g))
    assert 0.0288 < sign < 0.02881 and abs(overlap) > 0.96
    A = f.field[e] * f.phase[None, :] ** local.SLOTS[:, None]
    h = trace[local.SLOTS]
    # Book the first sharp return separately and evolve raw seam records.
    E = np.zeros(len(f.edges))
    phi = np.zeros(len(f.area))
    readings = []
    for k in range(local.SLOTS[-1] + 3):
        if k == 0:
            E[f.edges.index((0, 3))] += 3
        if k == 1:
            E[f.edges.index((0, 3))] -= 3
        if k >= 2:
            readings.append(E[e])
        phi -= (f.c.T @ E) / 3
        E += f.c @ (phi / f.area) / 3
    independent = np.array(readings)[local.SLOTS]
    np.testing.assert_allclose(independent, 2 * (A @ u).real, atol=1e-12, rtol=0)
    responses = []
    for n in src.WAITS:
        plane = local.calibration(G, J, cross[n], h)[:, :2]
        z = W @ cross[n] @ W.T @ W @ independent / 2
        proj = plane
        v0 = W.T @ z - proj @ (proj.T @ G @ W.T @ z)
        w = v0 / sqrt(v0 @ G @ v0)
        coeff = A.conj().T @ w
        assert np.linalg.norm(coeff - f.phase**n * g / np.linalg.norm(g)) < 1e-8
        values = []
        for x, y in ROUTES:
            a, b = local.arms(f, tuple(sorted((x, y))))
            for arm in (a, b):
                val = exp(-0.5) * np.sin(2 * np.vdot(coeff, arm * f.phase**n).real)
                assert abs(val * (1 if x < y else -1) - sign) < 1e-8
                values.append(abs(val))
        responses.append(round(float(min(values)), 9))
    trials = ceil(2 * log(100) / 0.025**2)
    return dict(
        common_norm=round(float(np.linalg.norm(g)), 10),
        waits=src.WAITS,
        forward=responses,
        reverse=[-a for a in responses],
        one_copy_overlap=round(float(abs(overlap)), 10),
        binary_error_floor=int((1 - sqrt(1 - overlap**2)) / 2 * 1e9) / 1e9,
        sign_margin=0.025,
        sign_allowance=0.0038,
        successful_trials=trials,
    )


def run(mounted=False):
    t, c, a, D, strict, sha = src.chart(1, mounted)
    src.check_operations()
    prev = resolve.HERE / "result.json"
    old = json.loads(prev.read_bytes())
    assert old["archive_sha256"] == sha and strict[1, 3] == 1
    K = [t.seams.index(tuple(sorted(x))) for x in ROUTES]
    assert np.array_equal(
        c.toarray()[K], np.array([[-1], [1], [-1]]) * c.toarray()[K[1]]
    )
    f = local.Field(c.toarray(), a, t.seams, 1)
    response = odd(f)
    den, exact = currents(D)
    assert all(
        (exact[:, PATH[i]] - exact[:, PATH[i + 1]])[t.seams.index(local.PAIR)]
        == (exact[:, PATH[0]] - exact[:, PATH[1]])[t.seams.index(local.PAIR)]
        for i in range(3)
    )
    distances = []
    menu = menus(distances, t, den, exact)
    return dict(
        release=old["release"],
        manifest_sha256=src.PINS[0],
        archive_sha256=sha,
        parent_sha256=src.digest(prev),
        design_sha256=src.digest(HERE / "DESIGN.md"),
        path=list(PATH),
        ports=[list(k) for k in READ],
        unit=UNIT,
        error=0.002,
        pointer_sd=0.0005,
        four_read_miss_upper=ceil(4 * erfc(4 / sqrt(2)) * 1e9) / 1e9,
        menu=menu,
        nearest=distances,
        odd=response,
        launch_rate=old["rate_stay"],
        packet_lower=old["corrected_packet_lower"],
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--archive", action="store_true")
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    outfile = HERE / "result.json"
    result = run(args.archive)
    if args.write:
        outfile.write_text(json.dumps(result, indent=2) + "\n")
    assert result == json.loads(outfile.read_bytes())
    print("All hidden origins checked.")
