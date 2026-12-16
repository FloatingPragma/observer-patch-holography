"""Independent source and propagation checks on the three-response entropy trial."""

import json
from fractions import Fraction as F
from itertools import combinations
from math import cos, log, pi, sin

import numpy as np
import pytest

from . import q_overlap as q


def test_replay():
    record = json.loads(q.OUT.read_text())
    assert json.loads(json.dumps(q.report(), default=str)) == record
    panel, h, s, order = q.setup()
    g = panel.chart
    for label in "QSR":
        d = tuple(record[label]["link"])
        list(g.series(d, 2))
    for row, j in enumerate(order):
        state = q.launch(h, s, j), [F()] * len(g.area)
        assert sum(x * x for x in state[0].values()) == 32
        for n in range(1, 4):
            state = q.bs.fr.balance.step(g, state)
            for label in "QSR":
                obs = record[label]
                d = tuple(obs["link"])
                assert F(obs["electric"][n][row]) == state[0][d]
                for side, edge in zip(("left", "right"), (d, d[::-1]), strict=True):
                    k = g.index[edge]
                    assert (
                        F(obs["b_" + side][n - 1][row]) == state[1][k] * 3 * g.area[k]
                    )


def test_held_overlap_and_area():
    table = q.report()
    a, b = table["S"]["trit"], table["R"]["trit"]
    assert a == table["Q"]["trit"]
    assert len(set(zip(a, b, strict=True))) == 4
    for j, (x, y) in enumerate(zip(a, b, strict=True)):
        assert x * x + y * y == 1
        assert 81 * table["Q"]["electric"][2][j] == 1 + 37 * x + y
        assert 4374 * table["S"]["electric"][3][j] == -1319 + 402 * x + 18 * y
        assert 2916 * table["R"]["electric"][3][j] == -511 + 16 * x + 248 * y
    for name in "SR":
        obs = table[name]
        assert obs["weights"] == [1, 1]
        assert obs["area_slopes"][0][:2] == [0, F(-4, 729)]
        assert obs["area_slopes"][1][:2] == [0, 0]
        assert all(v <= 0 for col in obs["area_slopes"] for v in col)
        left, right = obs["b_left"][1], obs["b_right"][1]
        cross = q.slope([x * y for x, y in zip(left, right, strict=True)])
        assert cross == (F(-4, 729) if name == "S" else 0)
        assert (F(-4, 729) - 2 * cross) / 9 == obs["variance_slope"]
    for name in "QSR":
        obs = table[name]
        pairs = obs["electric"][obs["stop"] + 1]
        assert min(abs(x - y) for x, y in combinations(pairs, 2)) >= F(2, 243)
    assert q.slope([(x - F(1, 81)) ** 2 for x in table["Q"]["electric"][2]]) == F(
        1368, 6561
    )


@pytest.mark.parametrize("theta", [-pi / 12, 0, pi / 12, pi / 4])
def test_entropy_with_phase_control(theta):
    table = q.report()
    _, _, s, order = q.setup()
    for phase in (1, 1j):
        launch = cos(theta) * s.launch()
        launch[order[-1]] = phase * sin(theta)
        rates = abs(s.evolve(2, launch)[order]) ** 2
        p = (1 + phase.real * sin(2 * theta)) / 2
        np.testing.assert_allclose(
            rates, [(1 - p) / 2, p / 2, p / 2, (1 - p) / 2], atol=1e-14, rtol=0
        )

        def entropy(words, rates=rates):
            masses = [
                sum(z for w, z in zip(words, rates, strict=True) if w == v)
                for v in set(words)
            ]
            return -sum(z * log(z) for z in masses if z > 0)

        for label in "QSR":
            obs = table[label]
            centre = obs["centre"]
            first, last = obs["electric"][obs["stop"] : obs["stop"] + 2]
            var = sum(
                float(x - centre) ** 2 * y for x, y in zip(first, rates, strict=True)
            )
            truth = entropy(last) - entropy(first)
            assert truth == pytest.approx(
                log(2) * (p if label == "R" else 1 - p), abs=1e-13
            )
            assert truth == pytest.approx(
                log(2) * (1 - var / float(obs["step"]) ** 2), abs=1e-13
            )


def test_maximal_common_question_and_sector_controls():
    from itertools import product

    rows = q.report()
    x, y = rows["S"]["trit"], rows["R"]["trit"]

    # Any common deterministic label would give common binary indicators.
    def questions(trits):
        return {tuple(rule[z + 1] for z in trits) for rule in product((0, 1), repeat=3)}

    common = questions(x) & questions(y)
    assert common == {(0,) * 4, (1,) * 4, (0, 1, 1, 0), (1, 0, 0, 1)}
    _, _, s, order = q.setup()
    for sign, expected in ((1, (2, 1)), (-1, (1, 2))):
        v = s.launch()
        v[order[-1]] = sign
        rates = abs(s.evolve(2, v / np.sqrt(2))[order]) ** 2
        selected = [j for j in range(4) if abs(x[j]) == (sign + 1) // 2]
        np.testing.assert_allclose(rates[selected], [0.5, 0.5], rtol=0, atol=1e-14)
        assert tuple(len({trits[j] for j in selected}) for trits in (x, y)) == expected


def test_coherence_before_closure():
    """Continue BC, AB+CD twice. Count every Q1 value after the second period."""
    p, h, s, order = q.setup()
    probe = tuple(p.reg["panels"]["Q"]["tap"])
    g = p.chart
    by_name = [
        "".join(letter for letter in "ABCD" if w[s.owners.index(h[letter])] == 5)
        for w in s.words
    ]
    values = []
    for j in range(6):
        field, _ = q.bs.pw.iw.wave.advance(g, q.launch(h, s, j), [F()] * len(g.area))
        values.append(field[probe])
    assert dict(zip(by_name, values, strict=True)) == {
        "AD": 0,
        "BC": 0,
        "AC": F(2, 9),
        "BD": -F(2, 9),
        "AB": F(4, 9),
        "CD": -F(4, 9),
    }

    def stay(d):
        w = np.hypot(pi / 4, d)
        return np.exp(-1j * d) * (cos(w) + 1j * d * sin(w) / w)

    u, v = stay(4 / 108), stay(12 / 108)
    for sign in (1, -1):
        launch = s.launch()
        launch[order[-1]] = sign
        split = s.evolve(2, launch / np.sqrt(2))
        unmarked = abs(s.evolve(2, split)) ** 2
        marked = sum(
            abs(weight) ** 2 * abs(s.evolve(2, ray)) ** 2
            for weight, ray in zip(split, np.eye(6), strict=True)
        )
        for monitored, prob in enumerate((unmarked, marked)):
            rates = [
                sum(z for z, x in zip(prob, values, strict=True) if x == F(n, 9))
                for n in [0, 2, -2, 4, -4]
            ]
            if sign == 1:
                zero = (
                    (abs(u) ** 2 + abs(v) ** 2) / 4
                    if monitored
                    else abs(u + v) ** 2 / 4
                )
                small = (
                    (abs(u) ** 2 + abs(v) ** 2) / 8
                    if monitored
                    else abs(u - v) ** 2 / 8
                )
                expected = [
                    zero,
                    small,
                    small,
                    (1 - abs(u) ** 2) / 2,
                    (1 - abs(v) ** 2) / 2,
                ]
                assert (
                    abs(zero - (0.250595610956 if monitored else 0.501140100207))
                    < 1e-11
                )
            else:
                expected = [0.5, 0.25, 0.25, 0, 0] if monitored else [1, 0, 0, 0, 0]
            np.testing.assert_allclose(rates, expected, rtol=0, atol=1e-13)
