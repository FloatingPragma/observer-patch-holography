"""Direct unsharp colour records, spectral support and a failed clock control."""

from fractions import Fraction as F
import json
from math import sqrt

import numpy as np

from . import pair_beat as p, full_branches
from .history_check import compare

REC = json.loads(p.OUT.read_bytes())


def test_measurements():
    compare(p.read(), REC, ("filter", "slipped", "equal_at_checks"))
    _, cases = p.pc.samples()
    _, (a, b) = p.pc.b.sr.inputs()
    # Independent powers of the uncompressed 243-word release and two
    # whole-subspace Kraus branches, including both equal outcomes.
    sweep = b @ a
    q = (1 - sqrt(1 - p.EPS**2)) / 2
    assert q < 0.000626
    for idx, n in enumerate(p.CHECKS):
        u = np.linalg.matrix_power(sweep, n)
        for key in ("A", "B"):
            rho = cases[key]
            pairs = np.zeros((2, 2))
            for i, x in enumerate(p.signs()):
                avg = 0
                for sign in (1, -1):
                    arm = np.sqrt((1 + sign * p.EPS * x) / 2)
                    launch = arm[:, None] * rho * arm
                    avg = avg + launch
                    probs = np.diag(u @ launch @ u.conj().T).real
                    for j, y in enumerate(p.signs()):
                        pairs[i, j] += probs[y == sign].sum()
                np.testing.assert_allclose(
                    avg, (1 - q) * rho + q * x[:, None] * rho * x, atol=1e-14, rtol=0
                )
            actual = [pairs[0, 0], pairs[1, 1], (pairs[1, 0] + pairs[0, 1]) / 2]
            expected = np.array(REC["runs"][key]["equal_at_checks"][idx]) / p.SCALE
            np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-9)


def test_window_and_clock_contrast():
    # t is half the circular distance. Bound each side of the first zero.
    t = F(str(p.HALF_WIDTH)) / 2
    lower_pi, upper_pi = F(333, 106), F(355, 113)
    assert p.M * t == F("2.304")
    assert upper_pi / 2 < p.M * t < lower_pi
    u = upper_pi - p.M * t
    assert u < 1 and u - u**3 / 6 + u**5 / 120 < F(".75")
    assert p.M * (t - t**3 / 6) > F("2.303")
    assert (F(".75") / F("2.303")) ** 4 < F(".01125")
    s = lower_pi / p.M
    assert 1 / (p.M * (s - s**3 / 6)) ** 4 < F(".01027")
    err = 2 * 1e-6 / p.EPS + 1e-8
    for panel in REC["runs"].values():
        read = np.array(panel["filter"]) / p.SCALE
        shifted = np.array(panel["slipped"]) / p.SCALE
        assert min(read[:, :2].ravel()) - err > 0.016
        assert min(-read[:, 2]) - err > 0.0118
        assert max(abs(shifted).ravel()) + err < 0.0031
    contrast = (
        REC["runs"]["B"]["filter"][0][0] - REC["runs"]["A"]["filter"][0][0]
    ) / p.SCALE
    assert contrast - 2 * err > 0.00026
    for centre, limit in zip(p.CENTRES, (F("1.00272"), F("1.00224")), strict=True):
        a = F(str(centre))
        assert ((a + 2 * t) / (a - 2 * t)) ** 2 < limit
    assert F("1.0119") / F("1.00224") > F("1.0096")


def test_aliases_and_calibration():
    # Independent full-sector witnesses include the three-colour lines
    # after the first measurement and restore the repeated phase.
    base = full_branches.base.read()
    all_lines = full_branches.read()
    z = np.array(
        [
            complex(*q["z"]) / base["witness_unit"]
            for q in base["witness"] + all_lines["witness"]
        ]
    )
    z[all_lines["double"]] = -1
    differences = np.angle(z[:, None] * z.conj()[None, :])
    for centre in p.CENTRES:
        miss = abs(differences - centre)
        assert miss.min() < 1e-9
        assert ((miss < 1e-9) | (miss > 0.01)).all()
    # A synthetic single cosine. Independent analytic response with both aliases.
    m = p.M

    def analytic(t):
        return (np.sinc(m * t / (2 * np.pi)) / np.sinc(t / (2 * np.pi))) ** 4

    t = 1.65931
    n = np.arange(2 * m - 1)
    result = p.filters(np.cos(t * n))
    assert np.max(abs(result - p.filters(np.cos((2 * np.pi - t) * n)))) < 1e-10
    for omega, val in zip(p.CENTRES, result, strict=True):
        assert abs(val - (analytic(t - omega) + analytic(t + omega)) / 2) < 1e-11
