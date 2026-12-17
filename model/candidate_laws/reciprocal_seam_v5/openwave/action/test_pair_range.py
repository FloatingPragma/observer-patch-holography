"""Direct sector, charge-only inversion and interval checks on the long-range test."""

import itertools
import json
from math import hypot, pi, sin

import pytest
from flint import acb, acb_mat, arb, ctx

from . import pair_range as p


def test_field_elimination_and_dephasing():
    for y in p.GUESTS:
        state, edges = p.opening(y, True, 1)
        copied = {(w, f, t + (f,)): v for (w, f, t), v in state.items()}
        rates = p.law.distribution(p.law.release(copied, edges, 1))
        assert sum(q for (w, _), q in rates.items() if w[3] == 4) == pytest.approx(
            0.5, abs=1e-13, rel=0
        )
        (word, field, _) = next(iter(state))
        s = p.law.Sector(edges, dict(enumerate(word)), field)
        assert s.exterior == (-1, 0, 0, 0, 0, -1)
        assert tuple(tuple(sorted(p.ORDER[k] for k in a)) for a in s.layers) == p.SLOTS
        assert len(s.words) == 30
        for w, f in zip(s.words, s.fluxes, strict=True):
            x, y = w.index(5), w.index(1)
            assert p.fields(x, y, 1) == list(f)
            assert sum(e * e for e in f) == 5 + 3 * abs(x - y)


def test_records_calibration_and_prediction():
    r = p.report()
    old = json.loads(p.OUT.read_bytes())
    for key in ("manifest", "homes", "rank", "panel"):
        assert r[key] == old[key]
    for a, b in zip(r["settings"], old["settings"], strict=True):
        assert a["left_in"] == b["left_in"]
        for pair, saved in zip(a["rates"], b["rates"], strict=True):
            assert pair == pytest.approx(saved, abs=1e-13, rel=0)
        assert a["increments"] == pytest.approx(b["increments"], abs=1e-13, rel=0)
        assert a["increments"] == pytest.approx([1 / (9 * pi)] * 2, abs=1e-13, rel=0)
    a, b = r["settings"]
    assert a["rates"][0][1] < 0.5 < b["rates"][0][1]
    assert p.infer(*a["rates"][1]) == pytest.approx([pi / 4, 1 / 36], abs=1e-13, rel=0)
    for row, saved in zip(r["held"], old["held"], strict=True):
        assert row == pytest.approx(saved, abs=1e-12, rel=0)
        y, n, actual, prediction, shortcut, plateau = row
        assert abs(actual - prediction) < 1e-12
        if y == 0 and n == 4:
            assert shortcut - actual > 0.017 and plateau - actual > 0.022


def test_second_contact_separates_guests_with_equal_first_rates():
    first = [p.reading(4, strict, 0) for strict in (False, True)]
    assert [p.reading(5, strict, 0) for strict in (False, True)] == pytest.approx(
        first, abs=1e-13, rel=0
    )
    g = pi / 4
    second = []
    for y, swapped in ((4, 1), (5, 0)):
        # Link 3 starts at −3. Only a lower already at 3 can remain there.
        delta = (swapped**2 - 9) / 108
        w = hypot(g, delta / 2)
        predicted = (1 - first[1]) * (1 - (g * sin(w) / w) ** 2)
        state, edges = p.opening(y, True, 0)
        dist = p.law.distribution(p.law.release(state, edges, 2))
        rate = sum(prob for (word, _), prob in dist.items() if word[3] == 5)
        assert rate == pytest.approx(predicted, abs=1e-13, rel=0)
        second.append(rate)
    assert second == pytest.approx([0.236858056932, 0.236888054772], abs=5e-13, rel=0)
    assert second[1] - second[0] > 2 * 1e-5


def rate_at_four(q):
    """Independent interval evolution, strict on 2,3 and positive guest on 0."""
    n = len(p.PAIRS)
    u = None
    for active in p.SLOTS:
        generator = acb_mat(n, n)
        for i, (x, y) in enumerate(p.PAIRS):
            r = abs(x - y)
            generator[i, i] = acb(0, -(min(3, r) + q * max(0, r - 3)) / 36)
            for k in active:
                j = p.PAIRS.index(tuple(a + (a == k) - (a == k + 1) for a in (x, y)))
                generator[i, i] -= acb(0, arb.pi() / 4)
                generator[i, j] += acb(0, arb.pi() / 4)
        op = generator.exp()
        u = op if u is None else op * u
    ray = acb_mat(n, 1)
    ray[p.PAIRS.index((3, 0)), 0] = 1
    ray[p.PAIRS.index((2, 0)), 0] = -1
    for _ in range(4):
        ray = u * ray
    return sum(abs(ray[i, 0]) ** 2 for i, (x, _) in enumerate(p.PAIRS) if x == 3) / 2


def test_rate_errors_and_long_range():
    saved = json.loads(p.OUT.read_bytes())
    with ctx.workprec(100):
        for setting in saved["settings"]:
            rows = [[arb(r, 1e-5) for r in pair] for pair in setting["rates"]]
            assert all(abs(x - 1 / (9 * arb.pi())) < 4.2e-5 for x in p.gaps(rows))
        sharp, strict = [arb(r, 1e-5) for r in saved["settings"][0]["rates"][1]]
        t = (strict - arb(1) / 2) / sharp
        z = (1 + t * t).sqrt()
        g = (sharp.sqrt() * z).asin() / z
        dg, ds = abs(g - arb.pi() / 4), abs(2 * g * t - arb(1) / 36)
        assert dg < 1.1e-5 and ds < 3.3e-5
        allowance = 4 * (5 * dg + 9 * ds) + 1e-5 + 1e-12
        assert allowance < 0.00142
        values = [rate_at_four(arb(i) / 16) for i in range(33)]
        for left, right in itertools.pairwise(values):
            assert 16 * (left - right) > 0.021
        observed = next(r[2] for r in saved["held"] if r[:2] == [0, 4])
        assert abs(values[16] - observed) < 1e-12
        assert min(values[15] - values[16], values[16] - values[17]) > 0.00147
