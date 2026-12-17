"""Finite sharp histories, three actual handoffs and a uniform interval certificate."""

from fractions import Fraction as F
from itertools import combinations

import numpy as np
import pytest
from flint import acb, acb_mat, arb, ctx

from . import blind_line as b


def test_named_ends_and_reconstructed_positions():
    cases = list(b.cases())
    world = b.lens_archive.ldc(
        {k - b.lens_archive.BASE: r for k, r in cases[0][-1].items()}
    )
    counts = {row[0]: row[2] for row in world["rows"]}
    assert len(world["views"]) == 28
    for (line, *_), size in zip(cases, (3, 2, 3), strict=True):
        for view in world["views"]:
            assert len({tuple(view[h]) for h in line}) == size
    left, _, right = cases[1][0]
    assert left != right and counts[left] == counts[right]
    assert all(view[left] == view[right] for view in world["views"])


def test_handoffs():
    assert (
        b.sha256(b.FILE.read_bytes()).hexdigest()
        == "e951176f1618c4c1b376b0b9205410a64ac72a686501ab0156d93a641c5426f4"
    )
    expected = [(F(7, 256), (2, 3), 3), (F(1, 4), (2,), 3), (F(11, 128), (0, 2), 2)]
    for case, (mass, n, k) in zip(b.cases(), expected, strict=True):
        line, walls, edges, records = case
        word = {h: bytes.fromhex(x[4])[0] for h, x in records.items()}
        for d, i, j in edges:
            out = []
            for u, v in ((i, j), (j, i)):
                rec = records[u]
                slot = rec[2].index(v)
                t = bytes.fromhex(rec[4])
                assert (d, v) in b.vacancy.order(rec)
                assert t[slot + 2] == word[u]
                assert (
                    bytes.fromhex(rec[3])[4 + slot] & 15
                    == b.law.LOADS[word[u]] + 4 * b.law.LOADS[word[v]]
                )
                out.append(
                    (t[slot + 5], int(np.frombuffer(bytes.fromhex(rec[5]), "i1")[slot]))
                )
            (a, e), (c, f) = out
            assert e == -f and any(
                (z.left, z.right, z.flux) == (a, c, e)
                for z in b.law.write(word[i], word[j])
            )
            word[i], word[j] = a, c
        assert all(word[h] == bytes.fromhex(records[h][4])[1] for h in line + walls)
        assert all(word[h] == 6 for h in walls)
        counts = b.forecast(*case)
        assert {(w, e): m for (g, w, e), m in counts.items() if all(g)} == {
            ((1, k, 0), (0, 0)): mass / 2,
            ((1, 0, k), (0, -1)): mass / 2,
        }
        assert tuple(word[h] for h in line) in ((1, k, 0), (1, 0, k))
        # Minimum among subsets of the archived yes/no gates on these preparations.
        assert [n] == [
            mask
            for size in range(len(n) + 1)
            for mask in combinations(range(2 + len(walls)), size)
            if all(all(g[j] for j in mask) == all(g) for g, _, _ in counts)
        ]


def blocks():
    g, d = arb.pi() / 4, arb(1) / 108
    for a in (0, 2 * g):
        left = acb_mat([[2 * d + g, -g, 0], [-g, d + g, 0], [0, 0, a]])
        right = acb_mat([[a + 2 * d, 0, 0], [0, d + g, -g], [0, -g, g]])
        yield (-acb(0, 1) * right).exp() * (-acb(0, 1) * left).exp()


def test_native_period_with_both_orders():
    with ctx.workprec(128):
        refs = [
            np.array([[complex(x) for x in row] for row in m.tolist()])
            for m in blocks()
        ]
    for line, walls, edges, records in b.cases():
        left, c, right = line
        for g, w, f in b.forecast(line, walls, edges, records):
            if not all(g):
                continue
            s = b.law.Sector(
                [(c, left), (c, right)], dict(zip(line, w, strict=True)), f
            )
            assert s.layers == ((0,), (1,)) and len(s.words) == 6
            assert sum(
                abs(z) ** 2
                for z, ef in zip(s.evolve(1), s.fluxes, strict=True)
                if ef[0]
            ) == pytest.approx(0 if w[1] else 0.499996271665323, abs=2e-14, rel=0)
            V = np.column_stack([s.evolve(2, z) for z in np.eye(6)])
            for sign, m in zip((1, -1), refs, strict=True):
                T = np.zeros((6, 3))
                for i, (a, e) in enumerate(zip(s.words, s.fluxes, strict=True)):
                    z = [a[s.owners.index(h)] for h in line]
                    k = z.index(0)
                    assert e == ((1, -1), (0, -1), (0, 0))[k]
                    T[i, k] = (1 if z.index(1) < z.index(max(z)) else sign) / np.sqrt(2)
                np.testing.assert_allclose(V @ T, T @ m, atol=2e-14, rtol=0)


def adj(M):
    return M.conjugate().transpose()


def test_uniform_eight_stop_bound():
    with ctx.workprec(160):
        z = acb(arb(7).sqrt(), -3) / 4
        x = [acb(1), z, -z.conjugate()]
        f = [1] + [
            u * v.conjugate()
            for i, u in enumerate(x)
            for j, v in enumerate(x)
            if i != j
        ]
        assert len(f) == 7
        for k in range(1, 8):
            T = acb_mat([[r**i for r in f[:k]] for i in range(8)])
            G = (adj(T) * T) / 8
            for j in range(k):
                G[j, j] -= arb(62) / 100
            assert G.det().real > 0
        assert (
            min(abs(x[i] - x[j]) for i, j in combinations(range(3), 2)) > arb(82) / 100
        )
        assert (arb(1) / 54) / (arb(82) / 100 - arb(1) / 54) < arb(24) / 1000
        y = [(1 + i / arb(7).sqrt()) / 3 - arb(24) / 1000 for i in (0, 1, -1)]
        norm2 = sum((u * v) ** 2 for u, v in combinations(y, 2)) / 2
        assert (norm2 * arb(62) / 100).sqrt() - arb(5.5).sqrt() / 81 > arb(6) / 100


def test_local_copy_loss():
    with ctx.workprec(128):
        free, marked = [0] * 11, [0] * 11
        for m in blocks():
            init = acb_mat([[0, 0, 0], [0, 1, 0], [0, 0, 1]]) / 2
            f, r = init, init
            for n in range(1, 11):
                f = m * f * adj(m)
                r = m * r * adj(m)
                for j in (1, 2):
                    r[0, j] = r[j, 0] = 0
                free[n] += f[0, 0].real / 2
                marked[n] += r[0, 0].real / 2
            assert (r * r).trace().real - arb(1) / 3 < arb(1) / 10000
        for n in (2, 4, 8, 10):
            assert abs(free[n] - marked[n]) > arb(5) / 100
        assert abs(free[2] - arb("0.437475")) < arb("0.000001")
        assert abs(marked[2] - arb("0.312499")) < arb("0.000001")
