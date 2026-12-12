"""Blind return schedules and matched fields on the complete Level 1 sphere."""

import argparse
import json
from pathlib import Path

import networkx as nx
import sympy as sp

from ..separated_clock import compare as c

HERE = Path(__file__).resolve().parent


def scaled(x):
    """Exact floor in billionths."""
    return int(sp.floor(x * 10**9))


def geometry(g, m):
    n = len(g)
    a = list(range(n))
    lap = sp.Matrix(nx.laplacian_matrix(g, nodelist=a).toarray())
    G = sp.Matrix(m.exact.tolist()) / m.den
    assert lap * G == sp.eye(n) - sp.eye(n)[:, 0] * sp.ones(1, n)
    # Work of the difference of two companion settings.
    j = sp.Matrix(n, n, lambda i, k: (G[i, i] + G[k, k]) / 2 - G[i, k])
    d = nx.multi_source_dijkstra_path_length(g, c.PATH, weight=None)
    return lap, j, [d[i] for i in a]


def prices(m, d, duty):
    w = c.weight(duty)

    def avg(tab):
        return sp.Rational(sum(tab[k] * w[k] for k in c.KEYS)) / (18 * m.den)

    p = sp.zeros(len(d), 1)
    nset = set()
    for k, r in enumerate(d):
        if r >= 2:
            a, b = c.table(m, k)
            nset.add(avg(a))
            p[k] = avg(b)
    assert len(nset) == 1
    return nset.pop(), p


def solve(j, p, shell, exterior):
    """Use only shell prices and the paired gradient calibration."""
    s = len(shell)
    D = j.extract(shell, shell)
    A = D.row_join(sp.ones(s, 1)).col_join(sp.ones(1, s).row_join(sp.zeros(1)))
    y = p[shell, :].col_join(sp.ones(1))
    z = A.inv(method="DM") * y
    lam = z[:-1, :]
    assert min(lam) > 0 and sum(lam) == 1
    # Exterior probes were not used in solving the system.
    assert (
        p[exterior, :] - j.extract(exterior, shell) * lam
        == sp.ones(len(exterior), 1) * z[-1]
    )
    raw = lam.dot(p[shell, :])
    spread = lam.dot(D * lam) / 2
    assert spread >= 0
    return lam, raw, raw - spread


def sweep(lap, j, p, shell, exterior):
    """Column k is the unique inner replacement for exterior return k."""
    H = lap.extract(exterior, exterior).inv(method="DM")
    M = -lap.extract(shell, exterior) * H
    assert min(M) >= 0 and sp.ones(1, len(shell)) * M == sp.ones(1, len(exterior))
    # Unit dipole solves the full source equation with zero inner potential.
    inner = sorted(set(range(lap.rows)) - set(exterior))
    assert (
        lap.extract(inner, exterior) * H == -sp.eye(lap.rows).extract(inner, shell) * M
    )
    Jss = j.extract(shell, shell)
    Jsx = j.extract(shell, exterior)
    corrected = {}
    for k, x in enumerate(exterior):
        u = M[:, k]
        drop = H[k, k] / 2
        assert drop == u.dot(Jsx[:, k]) - u.dot(Jss * u) / 2
        corrected[x] = p[x] - drop
        assert corrected[x] == u.dot(p[shell, :]) - u.dot(Jss * u) / 2
    return M, corrected


def run(archive=None):
    c.r.quiet()
    g, m = c.input_sphere(archive)
    lap, j, d = geometry(g, m)
    rows = []
    for duty in (2, 1):
        n, p = prices(m, d, duty)
        shells = []
        prev = None
        for r in range(2, max(d) + 1):
            s = [i for i, t in enumerate(d) if t == r]
            x = [i for i, t in enumerate(d) if t > r]
            lam, raw, eq = solve(j, p, s, x)
            row = dict(
                radius=r,
                sites=len(s),
                minimum_weight=scaled(min(lam)),
                gap_schedule=scaled(n - raw),
                gap_equalized=scaled(n - eq),
            )
            if x:
                M, b = sweep(lap, j, p, s, x)
                if prev is not None:
                    before, cols = prev
                    # Moving a source to a nearer shell in two stages.
                    assert (
                        before[:, [cols.index(i) for i in s]] * M
                        == before[:, [cols.index(i) for i in x]]
                    )
                prev = M, x
                assert all(z >= eq for z in b.values())
                gap = {i: n - v for i, v in b.items()}

                def extreme(fn):
                    k = fn(gap, key=gap.get)
                    return dict(
                        receiver=k, raw=scaled(n - p[k]), matched=scaled(gap[k])
                    )

                assert all(v != 0 for v in gap.values())
                row.update(
                    exterior=len(x),
                    positive=sum(1 for v in gap.values() if v > 0),
                    low=extreme(min),
                    high=extreme(max),
                )
            shells.append(row)
        rows.append(dict(duty_x2=duty, neutral=scaled(n), shells=shells))
    return dict(
        level1_manifest_sha256=c.sphere.MANIFESTS["level1"],
        path=c.PATH,
        units="floor times 1e9 for weights, prices and N minus P gaps",
        results=rows,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    cli = argparse.ArgumentParser()
    cli.add_argument("--archive", type=Path)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    result = json.dumps(run(args.archive), indent=2) + "\n"
    path = HERE / "result.json"
    if args.write:
        path.write_text(result)
    assert path.read_text() == result
    print("Two preparations and all separated shells passed.")
