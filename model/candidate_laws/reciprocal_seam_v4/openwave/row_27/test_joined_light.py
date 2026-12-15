"""Independent leading taps and exact finite handoff controls."""

import json
import sympy as sp

from . import joined_light as j


def test_registered_moments_and_blind_histories():
    saved = json.loads(j.OUT.read_bytes())
    assert saved == json.loads(json.dumps(j.report(), default=str))
    assert j.LABELS == "HGIDCFBA" and j.FLUX == (-3, 0, -1, -3, -1, -1, -1)
    w, lap, s, arms, inc, _ = j.chart()
    assert inc == sp.Matrix.hstack(0 * s, 0 * s, -s, 0 * s, s, 0 * s, 0 * s)
    assert saved["labels"]["HI"] == saved["labels"]["DC"] == 0
    # An arbitrary normalized three-point distribution, retaining misses.
    pos, neg = sp.symbols("pos neg")
    y = (arms["P0"].T * j.propagate(w, lap, s, 1, 0 * s, 1))[0]
    assert y == -sp.Rational(4, 9)
    m, v = j.moments(y * (pos - neg), y**2 * (pos + neg))
    assert sp.expand((v + m) / 2) == pos and sp.expand((v - m) / 2) == neg
    assert j.moments(0 * y, y**2) == (0, 1) and j.moments(0 * y, 0 * y) == (0, 0)


def test_independent_fork_and_far_paths():
    saved = json.loads(j.OUT.read_bytes())["ports"]
    fork = json.loads(j.f.OUT.read_bytes())
    assert j.f.experiment(j.f.cached(fork["ports"]))["P_ports"] == fork["P_ports"]
    for p, result in fork["P_ports"].items():
        here = saved["P" + p]
        assert here["pilot"] == result["at_P"][here["write"] - 1]
        assert here["echo"] == result["leading_echo"]
    # G3 = H8 + H2. Use the independently calibrated aperture responses.
    field = j.d.a.replay()
    for r, key in [("P8", "at_P_2"), ("R10", "at_R_3")]:
        assert sum(field[key]) == sp.Rational(saved[r]["pilot"])
        assert field[key][0] == sp.Rational(saved[r]["alternate"])
    assert saved["P0"]["pilot"] == saved["P0"]["alternate"]
    assert sp.Rational(saved["P8"]["alternate"]) == -4 * sp.Rational(
        saved["P8"]["pilot"]
    )


def test_passive_difference_and_pilot_echo():
    w, lap, s, arms, _, _ = j.chart()
    r = arms["R10"]
    pilot = j.propagate(w, lap, s, 0, s, 3)
    electric = j.propagate(w, lap, s, -1, 0 * s, 3)
    assert electric[:, 0] == 4 * pilot[:, 0] / 3
    assert electric[:, 1:] - electric[:, :-1] == 4 * pilot[:, 1:] / 3
    # No sender-receiver alignment used for the pilot echo.
    gain = sp.Rational(-2, 3)

    def echo(t, p):
        return s.T * (
            j.propagate(w, lap, s, t, p, 6, r, gain) - j.propagate(w, lap, s, t, p, 6)
        )

    for t in (-1, 0, 1):
        diff = (echo(t, s) - echo(t, -s)) / 2
        assert list(diff) == [0] * 5 + [gain * sp.Rational(5, 23328) ** 2]
