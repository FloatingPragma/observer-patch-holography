"""Recover the two input angles and check alternative lifts on interval data."""

import json
from math import pi, sin

from flint import arb, ctx
import numpy as np

from . import blind_gap as b


def test_replay_and_held_rates():
    saved = json.loads(b.OUT.read_text())
    row = b.report()
    for key, actual in row.items():
        if key in ("branches", "BC", "columns", "appointments", "half_gap_cap_pi"):
            assert saved[key] == actual
        else:
            np.testing.assert_allclose(actual, saved[key], rtol=0, atol=2e-12)
    data = np.array(row["measured"])
    assert row["branches"] == [[0, 1], [0, 1]]
    assert row["next_residual"] > 0.00392
    np.testing.assert_allclose(row["predict_two"], data[:, 2], atol=1e-12, rtol=0)
    np.testing.assert_allclose(row["predict_third"], data[2, :2], atol=1e-12, rtol=0)
    assert abs(row["corrected_work_if_common"] - 1 / 72) < 1e-12
    # Allowing a different g for each arm defeats all these integer stops.
    alternatives = []
    for p, o, _ in data[:2]:
        w, r = b.fit(p, o)
        alternatives.append(b.lifts(w, r)[1, -1])
        for n in (1, 2, 3, 11):
            assert abs(sin(n * (pi - w)) ** 2 - sin(n * w) ** 2) < 1e-12
    assert abs(alternatives[0] - alternatives[1]) > 0.00392


def ranges(e):
    # Centre the uncertainty rectangles at the ideal v4 predictions.
    g = arb.pi() / 4
    d = arb(6 * e + 9) / 216
    a = (g * g + d * d).sqrt()
    hop = (g * a.sin() / a) ** 2
    odd = arb(1) / 2 - hop * d / g
    eps = arb("0.0002")
    radius = eps.union(-eps)
    p, o = hop + radius, odd + radius
    r = (arb(1) / 2 - o) / p
    t = (1 + r * r).sqrt()
    alpha = (p.sqrt() * t).asin()
    assert 0 < alpha < arb.pi() / 2
    choices = [
        (n * arb.pi() + s * alpha) / t
        for n in range(b.LIMIT + 1)
        for s in (1, -1)
        if (n or s > 0) and (n < b.LIMIT or s < 0)
    ]
    assert len(choices) == 2 * b.LIMIT
    predicted = b.forecast(p, o)
    held = (g * (2 * a).sin() / a) ** 2
    assert abs(predicted - held) < arb("0.00005")
    return choices, r, alpha


def test_uncertainty_on_all_lifts():
    with ctx.workprec(128):
        left, r, a = ranges(0)
        right, t, w = ranges(-1)
        assert a > w
        assert abs(left[0] - right[0]) < arb("0.00046")
        for i, x in enumerate(left):
            for j, y in enumerate(right):
                if i or j:
                    assert abs(x - y) > arb("0.003")
        g = (left[0] + right[0]) / 2
        assert abs(g - arb.pi() / 4) < arb("0.00026")
        chi = g * (r - t) / 3
        assert abs(chi - arb(1) / 108) < arb("0.00024")
        assert abs(3 * chi / 2 - arb(1) / 72) < arb("0.00036")


def test_one_positive_transfer():
    # Only first-visit BC rates enter the prediction for the changed inventory.
    observed = json.loads(b.OUT.read_text())["measured"]
    fit = b.decode(observed[0][:2], observed[1][:2])
    g, d = fit["exchange"], fit["chi"] / 2
    w = (g**2 + d**2) ** 0.5
    hop = (g * sin(w) / w) ** 2
    assert abs(hop - 0.4999962717) < 5e-11
    rail = b.OUT.parents[1] / "row_27"
    homes = json.loads((rail / "eleven_faces.json").read_text())["homes"]
    ids = [homes[c] for c in "GABCDEHJKLF"]
    raw = json.loads((rail / "rail_match.json").read_text())["edges"]
    links = [(ids[i], ids[j]) for i, j, *_ in sorted(raw, key=lambda e: e[-1])]
    assert b.BC in links
    sector = b.Sector(links, {i: int(i == ids[0]) for i in ids}, [0] * len(links))
    assert len(sector.layers) == 5
    for name in ("G", "J"):
        j = sector.owners.index(homes[name])
        i = next(i for i, word in enumerate(sector.words) if word[j] == 1)
        final = sector.evolve(5, np.eye(len(ids))[i])
        assert abs(1 - abs(final[i]) ** 2 - hop) < 1e-11

    with ctx.workprec(128):
        # On this box hop increases with g and decreases with |d|.
        lower_g = arb.pi() / 4 - arb("0.00026")
        upper_d = (arb(1) / 108 + arb("0.00024")) / 2
        angle = (lower_g**2 + upper_d**2).sqrt()
        lower_p = (lower_g * angle.sin() / angle) ** 2
        assert lower_p > arb("0.499736")
        assert 1 - (1 - lower_p).sqrt() > arb("0.29270")
