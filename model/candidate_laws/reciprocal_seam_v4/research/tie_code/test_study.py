"""Independent signs, native tie matrices and payment for terminal instruments."""

from fractions import Fraction as F
from functools import cache
from itertools import combinations

import numpy as np

from ..ties.study import tie
from ..work.rule import exchange
from .study import (
    Q,
    controls,
    detector,
    funds,
    groups,
    move,
    patterns,
    signed,
    small,
    source,
)


@cache
def pulse(stock, f):
    return tie(0, stock, f)[-1]


def test_small():
    values = small()
    for k in range(1, 6):
        m = pulse(k, 0)
        assert np.max(abs(m @ m - np.eye(2)[::-1])) < 1e-13
    assert values["whole_code_after_copy"] == F(11, 25)
    assert values["arrival_if_short"] == F(4, 5)
    assert values["pair_cap"] == (9, 9)
    assert values["pair_positions"] == (F(13, 16), F(1, 16), F(1, 8))


def test_native_motion():
    n = 15
    target = move((True,) * 9, n)
    assert target[0] == F(1937, 4096) and sum(target[1:-1]) == F(16047, 32768)
    assert move((True,) * 9, 8)[0] == 0 and move((True,) * 9, 9)[0] == F(1, 512)
    for p in (0, 1):
        d = controls(p)
        assert d["total"] == (92, 160)[p] and d["blocked"] == (F(5, 18), F(1, 18))[p]
        for short in (0, 1):
            total = 0
            for word, z in patterns(p).items():
                # Basis indexed by the position of the vacancy. For 0,stock
                # the left cut carries the sum preceding this stock.
                start = [0] + list(map(int, np.cumsum([Q[j] for j in word])))
                v = np.eye(10, dtype=complex)[:, 9]
                for t in range(n):
                    for i in range(t % 2, 9, 2):
                        f = start[i]
                        c = d["cap"][i] - short * (i == 8)
                        if f * f <= c:
                            v[i : i + 2] = pulse(word[i], f) @ v[i : i + 2]
                if not short:
                    assert np.max(abs(abs(v) ** 2 - np.array(target, float))) < 1e-12
                total += z * z * abs(v[0]) ** 2 / 162
            assert abs(total - float((1 - short * d["blocked"]) * target[0])) < 1e-12


def test_signed_camera():
    chart, layouts = source()
    assert len(chart["rim"]) == 10 and chart["leg"] == 1557806862
    for p, name in enumerate(("N", "P")):
        assert all(groups(p) == tuple(x[name]["triple_e"]) for x in layouts)
        w = signed(p)
        marks = {x: tuple(np.cumsum([Q[a] for a in x]) ** 2) for x in w}
        hits = survived = 0
        for x, v in w.items():
            degree = 0
            for i, j in combinations(range(9), 2):
                y = list(x)
                y[i], y[j] = y[j], y[i]
                y = tuple(y)
                if i // 3 == j // 3:
                    assert w[y] == -v
                if Q[x[i]] != Q[x[j]] and y in w:
                    degree += 1
                    survived += int(marks[x] == marks[y])
            assert degree == 8
            hits += degree
        trial = controls(p)
        assert F(hits, len(w)) == trial["score"] == 8
        assert F(survived, len(w)) == trial["copied_score"] == (F(8, 9), F(2, 9))[p]


def test_terminal_funding():
    for p in (0, 1):
        words = patterns(p)
        cap = detector(words)
        release = funds(words)[0]
        assert sum(cap) > sum(release)
        for x in words:
            for i, j in combinations(range(9), 2):
                y = list(x)
                for k in [*range(i, j), *range(j - 2, i - 1, -1)]:
                    f = sum(Q[t] for t in y[: k + 1])
                    step = exchange(y[k], y[k + 1], f, cap[k + 1] - f * f)
                    assert step.admitted
                    y[k], y[k + 1] = step.term.left, step.term.right
                    assert step.term.flux == sum(Q[t] for t in y[: k + 1])
                    assert step.reserve + step.term.flux**2 == cap[k + 1]
                y[i], y[j] = y[j], y[i]
                assert tuple(y) == x


def test_pair_echo_including_each_paid_link():
    for h, path in enumerate(([1], [0, 1, 0], [0])):
        cols = []
        for ordered in ((4, 5), (5, 4)):
            w = list(ordered)
            w.insert(h, 0)
            f = list(map(int, np.cumsum([Q[i] for i in w])[:2]))
            b = [9 - t * t for t in f]
            for edge in path:
                x = exchange(w[edge], w[edge + 1], f[edge], b[edge])
                assert x.admitted
                f[edge], b[edge] = x.term.flux, x.reserve
                w[edge], w[edge + 1] = x.term.left, x.term.right
            assert w[h] == 0 and f == list(np.cumsum([Q[i] for i in w])[:2])
            assert b == [9 - t * t for t in f]
            cols.append(int(next(v for v in w if v) == 5))
        swap = np.eye(2)[:, cols]
        odd = (np.eye(2) - swap) / 2
        assert np.array_equal(odd, np.array([[0.5, -0.5], [-0.5, 0.5]]))
        for rho, prob in ((odd, 1), (np.eye(2) - odd, 0), (np.eye(2) / 2, 0.5)):
            assert np.trace(odd @ rho) == prob
