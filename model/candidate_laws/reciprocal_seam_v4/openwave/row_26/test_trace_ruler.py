"""Trace calibration on two stationary comparisons to the same blank."""

from fractions import Fraction as F
import json

import numpy as np

from . import outer_mass as m


def test_match_independent_ledger_and_repeats():
    data = json.loads(m.OUT.read_bytes())
    ref, _, layers, _ = m.t.j.prepare()
    psi, _ = m.s.st.launch()
    for label, rho, numerators, odd in (
        ("uniform", m.s.mono("00000"), [0] * 5, (0, 0)),
        ("ref", ref, [2, 3, 3, 3, 2], (1, 1)),
        ("psi", psi, [2, 4, 5, 4, 2], (1, 2)),
    ):
        # Independent tags, decoded before looking at the active pair records.
        bank = np.asarray(data["trials"][label]["blank_tag"]) / m.UNIT
        q, _ = m.t.reg.f.decode(bank)
        np.testing.assert_allclose(3 * q, numerators, rtol=0, atol=1e-7)
        # Sweep pressure from the measured momentum currents, including ends.
        trial, _, _, _, k = m.t.sb.run(rho, layers)
        pressure = (k[:2, 1:] + k[:2, :-1]).mean(axis=0) / 2
        np.testing.assert_allclose(3 * pressure, odd[0], rtol=0, atol=1e-12)
        repeat = np.array(trial["repeat"]) / m.t.sb.UNIT
        for values in (repeat[0, [0, 2]], repeat[1, [3, 1]]):
            np.testing.assert_allclose(3 * (3 - 4 * values), odd, rtol=0, atol=1e-9)


def test_whole_and_central_scale():
    # A, D and d below use radians divided by pi.
    a = (F(1, 2) - F(1, 3)) / F(4, 3)
    u = (13 - 1 / a) / 5
    assert a == F(1, 8) and u == 1
    assert F(1, 2) == a * (17 - 5 * u) / 3
    # 50 pi^2/log(2), even with pi>3.14 and log(2)<.694.
    assert 50 * F("3.14") ** 2 / F(".694") > 710
    # Three spatial classes. Check the doubled reading identity at each
    # extreme. The residual and ratio inequalities then extend by linearity.
    small = F(".036") ** 2
    for j, (r, p) in enumerate(zip([2, 3, 3, 3, 2], [2, 4, 5, 4, 2], strict=True)):
        assert p - 2 * r == -2 + (j == 2)
        for u in (0, small):
            assert (p - u) * (3 - u) <= (r - u) * (5 - u)
    assert 1 / small > 771
    assert F("3.14") / 12 * (1 - small) / (8 - 2 * small) > F(".0326")
    # Signed exception. Reweight 290 and 481 only.
    b = 1 / (4 * (3 - small))
    assert b * (3 - small) / 3 == F(1, 12)
    assert b * (4 * (small - 1) + 5 * (2 - small) - small) / 3 == F(1, 6)
