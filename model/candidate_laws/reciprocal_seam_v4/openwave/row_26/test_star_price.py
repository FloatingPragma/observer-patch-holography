"""Fresh coupled probes, held responses, unresolved losses and interval checks."""

import json
from math import pi

from flint import arb, ctx
import numpy as np

from . import star_price as s


def test_data_and_contact_balance():
    fresh = s.report()
    saved = json.loads(s.OUT.read_text())
    for key in ("chart", "codes"):
        assert fresh[key] == saved[key]
    assert list(fresh["tap"]) == saved["tap"]
    for key in ("read", "means_1_2_marked_3", "recovered", "first_histogram"):
        for k, value in fresh[key].items():
            np.testing.assert_allclose(saved[key][str(k)], value, atol=1e-12, rtol=0)
    np.testing.assert_allclose(fresh["uniform"], saved["uniform"], rtol=0, atol=1e-12)
    assert saved["codes"] == [-156, -152, -4, 0, 4, 152, 156, 160]
    # The independent held single-charge calibration gives the same contact columns.
    faces, data = s.rail_work.survey()
    held = data["panels"]["P"]["held"]
    for a, b, c in ((1, 2, 39), (4, 5, -1)):
        assert abs((held[a][1] - held[b][1]) / data["denominator"] - c / 162) <= 1e-6
    h, edges, g, _ = s.chart()
    for word in s.WORDS:
        labels, e = s.prepare(word, h, edges)
        assert sum(x * x for x in e.values()) == 6 * len(word)
        assert all(sum(e[k] for k in bd) == 0 for bd in g.boundary)
        for pair in s.PAIRS:
            edge = tuple(h[k] for k in pair)
            sector = s.Sector([edge], {x: labels[x] for x in edge}, [int(e[edge])])
            if len(sector.words) == 1:
                continue
            v = sector.evolve(1)
            p = abs(v[1]) ** 2
            o = (1 - np.vdot(v, v[sector.swaps[0]]).real) / 2
            assert abs(pi / 4 * (0.5 - o) / p - 1 / 27) < 1e-13
            assert abs(8 * p / 108 + pi / 4 * (2 * o - 1)) < 1e-13


def test_mixture_and_missing_attempts():
    setup = s.chart()
    bins = [s.table(word, setup) for word in s.WORDS]
    for weights in [*np.eye(8), np.arange(1, 9) / 36, np.full(8, 1 / 8)]:
        hist = {}
        for q, row in zip(weights, bins, strict=True):
            for k, rates in row.items():
                hist[k] = hist.get(k, 0) + q * rates
        np.testing.assert_allclose(sum(hist.values()), 1, atol=1e-13, rtol=0)
        h = sum(s.count(k) * rates for k, rates in hist.items())
        read = s.infer(*h[:3])
        stars = sum(len(word) * x for word, x in zip(s.WORDS, weights, strict=True))
        assert abs(read["electric"] - stars / 36) < 1e-12
        if stars == 0:
            assert read == {"stars": 0, "electric": 0}
            continue
        assert abs(read["three"] - h[-1]) < 1e-12
        assert abs(read["exchange"] - pi / 4) < 1e-12
        # Detected attempts reduced by 1/4 look exactly like a larger empty fraction.
        for gain in (1.0, 0.75):
            thin = {k: gain * r[0] for k, r in hist.items()}
            thin[0] += 1 - gain
            obs = s.infer(*(gain * h[:3]))
            assert abs(obs["detuning"] - 1 / 27) < 1e-12
            assert abs(obs["electric"] - gain * stars / 36) < 1e-12
            decoded = s.recover(thin, obs["hop"])
            target = gain * weights
            target[0] += 1 - gain
            np.testing.assert_allclose(
                [decoded[w] for w in s.WORDS], target, atol=1e-12, rtol=0
            )


def test_uniform_resolution():
    with ctx.workprec(128):
        h1, h2, marked, h3 = [arb(x, "1e-6") for x in s.report()["uniform"]]
        p = 1 - marked / (2 * h1)
        m = h1 / p
        t = 1 - h2 / (4 * h1)
        d = t.sqrt().asin() * (1 - p / t).sqrt()
        assert abs(3 * m * d / 4 - arb(5) / 144) < 0.00005
        assert abs(d - 1 / arb(27)) < 0.00005
        assert abs(m - arb(5) / 4) < 0.000007
        assert abs(h1 * (3 - 4 * t) ** 2 - h3) < 0.00001
