"""Separate incidence, work and finite oscillator checks."""

from fractions import Fraction
import json
import numpy as np
from scipy.linalg import expm

from . import study as s

m = json.loads(s.FILE.read_text())
raw = json.loads(s.old.FILE.read_text())


def test_replay():
    assert s.run() == m


def test_costs_and_phase():
    t, c, A, D, *_ = s.src.chart(1, False)
    G = np.linalg.pinv((D @ D.T).toarray(), hermitian=True)
    delta = np.eye(80)[78] - np.eye(80)[37]
    assert abs((3 + delta @ G @ delta) / 108 - m["threshold"] / s.U) < 1.0e-11
    for (k, x, y), (a, b) in zip(m["pilots"], m["contrasts"], strict=True):
        shift = np.eye(80)[y] - np.eye(80)[x]
        E = -np.eye(80)[k] + (G @ delta if x == 78 else 0)
        assert abs(108 * np.arctan2(-b, a) - 1 - 2 * shift @ E) < 1e-9
    z = json.loads(s.ECHO.read_text())
    assert (
        abs(float(Fraction(z["clock_price"])) / 6 - m["phase"]["slope"] / s.U) < 1e-11
    )
    C = c.toarray()
    k = np.linalg.eigvalsh((C / A) @ C.T)[-26:]
    np.testing.assert_allclose(
        np.arccos(1 - k / 18), np.array(m["angles"]) / s.U, atol=6e-11, rtol=0
    )


def test_oscillators():
    # Direct exponential with arbitrary complex phases, no empty rates.
    pair = json.loads(s.old.transfer.charges.FILE.read_text())
    a, b = [np.sqrt(np.array(x["displacement_power"]) / s.U) for x in pair["cases"]]
    C = np.array(pair["pair"]["reference"]) / s.U
    b *= np.sign(C)
    ladder = np.diag(np.sqrt(np.arange(1.0, 12)), 1)
    for j, sign in enumerate((1, -1)):
        rates = np.zeros(2)
        for y in [a, sign * b, a + sign * b]:
            D = [expm(1j * v * (ladder + ladder.T)) for v in y]
            for offset in (0, 1):
                amp = np.prod(
                    [K[int(k == 15), int(k == 20 + offset)] for k, K in enumerate(D)]
                )
                rates[offset] += abs(amp) ** 2 / 4
        for p, r in zip(rates, m["rows"], strict=True):
            assert abs(p - r["observed"][j] / s.U) < 2.0e-12
            assert abs(p - r["predicted"][j] / s.U) < 2.0e-12
            assert (
                abs(
                    p * (1 if r["drop"] < m["threshold"] else 0.5)
                    - r["routed"][j] / s.U
                )
                < 2.0e-12
            )
        assert rates[1] > 1.8 * rates[0]


def test_threshold_and_routing():
    e = np.array(raw["work"]) / s.U
    w = float(Fraction(raw["active"]))
    g = [x - y for x in e for y in e if x > y]
    assert sum(v > w for v in g) == m["above"] == 262
    assert (
        sum(np.arcsin(x / 6) - np.arcsin(y / 6) > w / 6 for x in e for y in e)
        == 262 + m["misplaced"]
    )
    assert min(abs(v - w) for v in g) > 0.00432
    p = m["split"] / s.U
    assert abs(p * e[14] + (1 - p) * e[16] - e[15]) < 1e-9
