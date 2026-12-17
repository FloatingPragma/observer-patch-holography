"""Check the split-visit calibration directly on the registered Q apertures."""

import json
from fractions import Fraction as F
from itertools import product
from math import pi

import pytest

from . import q_shear as s


def test_independent_registered_response():
    q = s.q
    p, h, panel, ids = q.strip.q.apparatus()
    g = p.chart
    assert (g.area[3], g.area[10]) == (2, 1)
    assert len(g.boundary[10]) == 6
    assert q.READ[::-1] in g.boundary[10]
    assert q.READ in g.boundary[3] and q.AB in g.boundary[3]
    for i in ids:
        e = q.strip.q.sharp(h, panel, i, False)
        x, z = q.fb.step(g, q.fb.step(g, (e, [F()] * len(g.area))))
        base = q.fb.step(g, (x, z))[0][q.READ]
        for c, d, u in product((1, -1), repeat=3):
            live = x.copy()
            for edge in g.boundary[12]:
                q.fb.add(live, edge, c)
            for edge in g.boundary[10]:
                q.fb.add(live, edge[::-1], d)
            assert live[q.AB] == x[q.AB]
            for v in {a for a, _ in live}:
                assert sum(live[v, abs(j)] - x[v, abs(j)] for j in g.rows[v]) == 0
            reply = q.strip.next_record(g, (live, z), [F(), F(), u * q.strip.UNIT])
            assert reply[q.READ] - base == F(c, 9) + F(5 * d, 18) - F(3 * u, 2)
            assert s.shift(g, c, d, u) == (d, -F(3 * u, 2), F(c, 9) - F(13 * d, 18))


def test_replay_and_inversion():
    saved = json.loads(s.OUT.read_bytes())
    now = s.report()
    for key in ("nominal", "same_product_AD"):
        for row, expected in zip(now.pop(key), saved.pop(key), strict=True):
            for name in ("sharp", "held", "phase", "hop", "inferred"):
                assert row.pop(name) == pytest.approx(
                    expected.pop(name), abs=1e-12, rel=0
                )
            assert row == expected
    assert now == saved
    g = s.q.strip.q.apparatus()[0].chart
    for case in s.q.incident():
        for a, b, k, t in [(1, 1, 1, pi / 4), (1.6, 0.54, -1.35, -0.8)]:
            r = s.trial(g, case, electric=a, magnetic=b, gain=k, bias=2.89, turn=t)
            inferred = r["inferred"]
            assert [
                inferred[y]
                for y in ("electric", "magnetic", "gain", "exchange", "prediction")
            ] == pytest.approx([a, b, k, t, r["held"]], abs=1e-12, rel=0)
            old = s.q.trial(case, electric=a, magnetic=b, gain=k, bias=2.89, turn=t)
            assert inferred["C"] == pytest.approx(old["calibration"], abs=1e-13)
            assert (r["phase"][0] - r["phase"][1]) / 2 == pytest.approx(
                old["phase"], abs=1e-13
            )


def test_controls_and_transfer_assumptions():
    g = s.q.strip.q.apparatus()[0].chart
    case = list(s.q.incident())[1]
    first, second = [
        s.trial(g, case, electric=a, magnetic=b, turn=pi / 8)["inferred"]
        for a, b in ((0.5, 0.5), (1, 0.25))
    ]
    for key in ("C", "D", "exchange"):
        assert first[key] == pytest.approx(second[key], abs=1e-13)
    assert [first["P"], second["P"]] == pytest.approx([-0.75, -0.375])
    # Quadratic pickup cd on the launch panel is invisible as a separate term.
    base = s.trial(g, case)
    aliased = [
        m + c * d / 100 for (c, d, _), m in zip(s.SETTINGS, base["sharp"], strict=True)
    ]
    assert s.recover(aliased)["prediction"] - (base["held"] + 0.01) == pytest.approx(
        -0.02
    )
    # A doubled phase and a drifting phase-arm receiver have different effects.
    wrong = s.trial(g, case, phase_scale=2)
    bad = wrong["inferred"]
    assert bad["prediction"] == pytest.approx(wrong["held"])
    assert [bad["electric"], bad["magnetic"]] == pytest.approx([0.5, 2])
    # A face-10 turn in the reverse orientation raises READ by one.
    # Its interferometric order comparison tests the phase dial separately.
    for angle in (1 / 6, 1 / 3):
        observations = s.q.strip.order_signs(angle, gain=0.7 - 0.2j)
        assert s.q.strip.infer_angle(observations) == pytest.approx(angle, abs=1e-14)
    fringe = s.trial(g, case, gain=2)["phase"]
    r = (fringe[0] - fringe[1]) / 2
    assert s.q.infer(case[2], base["hop"], r, base["inferred"]["C"]) == pytest.approx(
        pi / 8
    )
    with pytest.raises(ValueError):
        s.recover([1, 1, 1, 1])


def test_exact_error_box():
    # Both denominators keep one sign, so extrema occur at vertices.
    def answer(c, d, u):
        return F(c, 9) + F(5 * d, 18) - F(3 * u, 2)

    eps = F(1, 100000)
    deviations = []
    for noise in product((-eps, eps), repeat=5):
        measurements = [
            answer(*setting) + v
            for setting, v in zip(s.SETTINGS, noise[:4], strict=True)
        ]
        r = s.recover(measurements)
        assert r["gain"] > 0 > r["P"]
        error = {key: abs(r[key] - 1) for key in ("gain", "electric", "magnetic")}
        error["held_residual"] = abs(r["prediction"] - answer(*s.HELD) - noise[-1])
        deviations.append(error)
    assert {k: max(row[k] for row in deviations) for k in s.bounds()} == s.bounds()
