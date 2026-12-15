"""Independent matching orbits, active generators and terminal comparisons."""

from itertools import combinations, product
import json
from math import sqrt

import numpy as np
import pytest

from . import credit_sector as c

DATA = json.loads(c.OUT.read_bytes())


def price(w):
    # Direct left-to-right accumulation of the flux, including the companion.
    q = [0 if x in (0, 4) else (1 if x == 1 else -3) for x in w]
    total = sum(q)
    return sum(x * x for x in np.cumsum([-total, *q])[1:]) - 6 * total**2


def tagged(w, side):
    q = [x for x in w if x]
    weak = (5, 4, 5) if side == "N" else (4, 4, 5)
    return all(
        sorted(q[i : i + 3]) == [1, 1, x] for i, x in zip((0, 3, 6), weak, strict=True)
    )


def gap(w):
    p = [j for j, x in enumerate(w) if x]
    return p[3] - p[2] - 1, p[6] - p[5] - 1


def seeds(side, level):
    for weak in combinations(range(10), 3):
        for hole in range(10):
            if hole in weak:
                continue
            w = [0] * 8 + [int(i != hole) for i in range(10)]
            for k, v in zip(weak, (5, 4, 5) if side == "N" else (4, 4, 5), strict=True):
                w[k + 8] = v
            if price(w) == level and tagged(w, side):
                yield tuple(w)


def orbit(w, edges):
    used = [j for j in edges if w[j] != w[j + 1]]
    for moves in product((False, True), repeat=len(used)):
        z = list(w)
        for i, active in zip(used, moves, strict=True):
            if active:
                z[i], z[i + 1] = z[i + 1], z[i]
        yield tuple(z)


def test_closed_support_by_orbit_average():
    homes, schedule = c.schedule()
    assert homes == DATA["holders"] and [list(s) for s in schedule] == DATA["links"]
    assert 16.4 < c.STAR < 16.41
    assert abs(c.STAR - DATA["N_threshold"]) < 1e-11
    claimed = c.barrier(schedule)
    assert json.loads(json.dumps(claimed)) == DATA["strict_N"]
    words = set(seeds("N", 12)) | set(seeds("N", 16))
    assert words == set(c.seeds("N", 12)) | set(c.seeds("N", 16))
    seen = set(words)
    for row in claimed["visits"]:
        old = words
        for active, count in zip(schedule, row, strict=True):
            edges = [i - 438 for i in active]
            out = set()
            for w in words:
                group = set(orbit(w, edges))
                r = sum(map(price, group))
                if r <= 16 * len(group):
                    out.update(group)
            assert len(out) == count
            seen.update(out)
            words = out
    assert old == words and len(words) == 94
    assert len(seen) == 284
    assert sorted({gap(w) for w in seen}) == [(0, 0), (0, 1), (1, 0)]
    assert min(i for w in seen for i, x in enumerate(w) if x) == 5


def direct(state, active, signs, cap):
    # Diagonalize full blocks, including cross-pair colour turns. No use of
    # the scalar lower bound or analytic product of negative projectors.
    edges = [k - 438 for k in active]
    out = {}
    todo = set(state)
    eye = np.eye(5)
    zero = np.zeros_like(next(iter(state.values())))
    while todo:
        group = sorted(orbit(min(todo), edges))
        todo.difference_update(group)
        index = {x: i for i, x in enumerate(group)}
        h = np.zeros((len(group), 5, len(group), 5), complex)
        for i, w in enumerate(group):
            h[i, :, i] = price(w) * eye
            for k in edges:
                y = list(w)
                y[k], y[k + 1] = y[k + 1], y[k]
                turn = signs[w[:k].count(1)] if w[k] == w[k + 1] == 1 else eye
                h[i, :, i] += (27 * np.pi) * eye
                h[index[tuple(y)], :, i] -= (27 * np.pi) * turn
        a = h.reshape(5 * len(group), -1)
        np.testing.assert_allclose(a, a.conj().T, atol=1e-12, rtol=0)
        e, v = np.linalg.eigh(a)
        keep = e <= cap + 1e-9
        if not keep.any():
            continue
        assert np.ptp(e[keep]) < 1e-9
        u = v[:, keep]
        x = np.concatenate([state.get(w, zero) for w in group])
        y = u @ (np.exp(-1j * e[keep, None] / 108) * (u.conj().T @ x))
        out.update(zip(group, y.reshape(len(group), 5, -1), strict=True))
    return out


@pytest.mark.parametrize("side", "NP")
def test_reaching_the_threshold(side):
    signs, ray, inputs = c.launch(side)
    _, schedule = c.schedule()
    tables = DATA["B9_N"] if side == "N" else [DATA["B9_P"]]
    for table in tables:
        start = sorted(seeds(side, table["price"]))
        assert start == sorted(c.seeds(side, table["price"]))
        assert len(start) == table["seeds"]
        original = np.stack([inputs[w] for w in start])
        state = {
            w: np.outer(ray, col)
            for w, col in zip(start, np.eye(len(start)), strict=True)
        }
        cap = c.STAR if side == "N" else 30
        for n, active in enumerate((*schedule, *schedule[:2]), 1):
            assert not any(min(gap(w)) > 0 for w in state)
            compare = c.visit(state, active, signs, side)
            state = direct(state, active, signs, cap)
            assert set(state) == set(compare)
            assert (
                np.linalg.norm(np.stack([y - compare[w] for w, y in state.items()]))
                < 1e-11
            )
            if side == "N" and n == 9:
                assert all(w[10] == w[14] == 0 for w in state if min(gap(w)) > 0)
        transfer = np.stack(
            [
                ray.conj() @ x
                for w, x in state.items()
                if min(gap(w)) > 0 and tagged(w, side)
            ]
        )
        assert len(transfer) == table["orders"]
        assert abs(np.linalg.norm(transfer) - table["frobenius"]) < 1e-11
        hits = np.linalg.norm(transfer @ original, axis=0) ** 2
        np.testing.assert_allclose(hits * 1e18, table["hits_at_1e18"], atol=2, rtol=0)
        assert (sqrt(min(hits) - 1e-15) - 0.00008 * 1e-5) ** 2 > 4e-13
        assert np.linalg.svd(transfer @ original, compute_uv=False)[1] < 1e-13
