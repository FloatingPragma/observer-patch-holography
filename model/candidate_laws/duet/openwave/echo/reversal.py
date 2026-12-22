"""Face reports before, between and after opposite payments, with signed controls."""

from functools import cache
import json
from pathlib import Path
import sys

import numpy as np

from ... import candidate as law
from ..calorimeter.flight import apparatus

OUT = Path(__file__).with_suffix(".json")


@cache
def frame():
    graph, adj, bound = apparatus()
    mesh, D, raw = graph
    signs = [int(c[np.flatnonzero(c)[0]]) for c in raw.T]
    return mesh, D, raw * np.array(signs), adj, bound


def algebra():
    """Verify the rational projection onto im D^T on all 30 payment edges."""
    mesh, D, C, _, _ = frame()
    gram = D.T @ D
    # DC=0. P fixes D^T and kills C. Connected graph and connected
    # face adjacency give the complementary ranks 19 and 11.
    assert not np.any(D @ C)
    assert np.array_equal(D.sum(axis=0), np.zeros(30))
    A = 3 * np.eye(20, dtype=int) - D @ D.T
    F = np.abs(C.T @ C) - 5 * np.eye(12, dtype=int)
    assert (A >= 0).all() and np.all(A.sum(axis=0) == 3)
    assert (F >= 0).all() and np.all(F.sum(axis=0) == 5)
    for mat in [A, F]:
        assert np.all(np.linalg.matrix_power(mat + np.eye(len(mat), dtype=int), 6) > 0)
    # Float solve only proposes P. Verify every identity over the integers.
    P = np.rint(120 * D.T @ np.linalg.solve(D @ D.T + np.ones((20, 20)), D)).astype(int)
    assert np.array_equal(P @ D.T, 120 * D.T) and not np.any(P @ C)
    assert np.array_equal(D @ P, 120 * D)
    identity = np.eye(30, dtype=int)
    for i in range(30):
        star = np.flatnonzero(gram[:, i])
        # Two endpoints and four distinct neighbours, with four leaves.
        assert (
            len(star) == 5
            and sorted(abs(D[:, star]).sum(axis=1)) == [0] * 14 + [1] * 4 + [3] * 2
        )
        assert np.array_equal(
            (D @ gram)[:, i], (3 * np.eye(20, dtype=int) - A) @ D[:, i]
        )
        # The factor 3-sqrt(5) is irrational. A coefficient vanishes
        # precisely when its two rational coefficients vanish.
        assert np.count_nonzero((P[:, i] != 0) | (gram[:, i] != 0)) == 26
        assert np.count_nonzero(P[:, i] - 120 * identity[:, i]) == 26
    k = mesh.pair.tolist().index([3, 8])
    a, b = mesh.pair[k]
    # 3 to 8 is negative under native convention.
    assert D[a, k] == 1 and D[b, k] == -1 and P[k, k] == 76
    return dict(
        edges=len(mesh.pair),
        scale=120,
        projected=P[:, k].tolist(),
        local=gram[:, k].tolist(),
    )


def trial(sign):
    """Sign zero for the reversal. Otherwise open opposite loads on 3 and 8."""
    mesh, _, C, adj, bound = frame()
    load = np.ones(20, int)
    load[3] += sign
    load[8] -= sign
    s = law.ExponentialRepair(load, *apparatus()[0])
    s.reserve2[:] = 6
    s.reserve2[3] += 1
    s.hands[:] = np.eye(5)[4]
    s.energy2 = s.total()
    s.check()
    rng = np.random.default_rng([20261222, 1251, sign + 1])
    k = mesh.pair.tolist().index([3, 8])
    ticks = [0] * 20
    visits = []

    def ask(kind, i, j):
        op = law.Opportunity(kind, i, j)
        actors = s.actors(op)
        attempts = []
        while True:
            r, answers = s.compare(op, rng)
            bits = ""
            for h, ans in zip(actors, answers[: len(actors)], strict=True):
                assert ans["home"] == h
                ready = ans["answer"] == "ready"
                ticks[h] += int(ready)
                bits += "R" if ready else "W"
            attempts.append(
                bits + "".join(str(x["answer"]) for x in answers[len(actors) :])
            )
            if r["outcome"] != "waiting":
                break
        visits.append(
            [
                kind,
                i,
                j,
                attempts,
                [ticks[h] for h in actors],
                r["before"]["reserve2"],
                r["after"]["reserve2"],
            ]
        )
        return r

    def scan():
        readings = []
        edges = {}
        for f, c in enumerate(C.T):
            r = ask("face", f, 0)
            assert r["outcome"] == "stable"
            v = r["before"]["electric"]
            indices = np.flatnonzero(c)
            for e, x in zip(indices, v, strict=True):
                assert edges.setdefault(e, x) == x
            readings.append(int(c[indices] @ v))
        assert len(edges) == 30
        E = [edges[i] for i in range(30)]
        assert readings == (C.T @ E).tolist()
        return dict(links=E, sums=readings)

    scans = [scan()]
    assert not any(scans[0]["links"])
    if sign:
        assert ask("load", k, 0)["outcome"] == "strict"
        scans.append(scan())
        assert scans[1]["sums"] == (-sign * C[k]).tolist()
        assert np.count_nonzero(scans[1]["sums"]) == 2
    else:
        for direction in (0, 1):
            r = ask("reserve", k, direction)
            assert r["outcome"] == "transferred"
            assert r["before"]["reserve2"] == ([7, 6] if not direction else [6, 7])
            scans.append(scan())
            assert scans[-1] == scans[0]
    s.check()
    assert np.all(s.load == 1) and np.max(abs(C.T @ s.electric)) <= 1
    assert law.sphere._consent(s.load, np.array(adj).T, bound) == 0
    heard = [1 << i for i in range(20)]
    for _ in range(bound):
        heard = [
            old | heard[a] | heard[b] | heard[c]
            for old, (a, b, c) in zip(heard, adj, strict=True)
        ]
    assert bound == 5 and set(heard) == {(1 << 20) - 1}
    return dict(sign=sign, scans=scans, visits=visits, ticks=ticks, delivery=bound)


def verify(write=False):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    result = dict(algebra=algebra(), trials=[trial(sign) for sign in (0, 1, -1)])
    if write and not OUT.exists():
        with OUT.open("x") as f:
            print(json.dumps(result, separators=(",", ":")), file=f)
    assert result == json.loads(OUT.read_text())
    return result


if __name__ == "__main__":
    for row in verify(sys.argv[1:] == ["--record"])["trials"]:
        print(
            row["sign"],
            [s["sums"] for s in row["scans"]],
            [v for v in row["visits"] if v[0] != "face"],
        )
