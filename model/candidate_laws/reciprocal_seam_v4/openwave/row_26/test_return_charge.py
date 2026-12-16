"""Blind finite waits, then an independent comparison with labelled energy modes."""

from fractions import Fraction as F
import json
import math

import numpy as np
import pytest

from . import return_charge as rc


def test_dephase_and_hold():
    g, p2, p4, weights = rc.calibrate()
    assert p2 > 0.99 and 0 < p4 < 0.00002 and min(weights) > 0.12
    assert sum(weights) == pytest.approx(1)
    for t in (-1, 0, 1):
        for i in range(2):
            m = rc.contact(t, i)
            rays = np.array([m.evolve(n) for n in rc.AGES])
            rho = (rays.T * weights) @ rays.conj()
            energies, basis = np.linalg.eigh(m.hamiltonian)
            assert energies[0] < energies[1]
            pops = np.abs(basis[0]) ** 2
            np.testing.assert_allclose(
                basis.T @ rho @ basis, np.diag(pops), rtol=0, atol=1e-13
            )
            p, o = weights @ np.array([rc.rates(m, n) for n in rc.AGES])
            inferred = rc.decode(g, p, o)
            assert inferred["log_odds"] == pytest.approx(
                math.log(pops[0] / pops[1]), abs=1e-13
            )
            assert inferred["work"] == pytest.approx(t / 27 if i == 0 else 0, abs=1e-13)
            np.testing.assert_allclose(
                inferred["first"], rc.rates(m, 1), rtol=0, atol=1e-13
            )
            if i == 0 and t:
                # Blind sign reversal misses the odd port and keeps the hop.
                wrong = rc.decode(g, p, 1 - o)
                assert wrong["first"][0] == pytest.approx(inferred["first"][0])
                assert abs(wrong["first"][1] - inferred["first"][1]) > 0.047
                # A fair 0,2 wait dephases resonance only. Work ratio still passes.
                unfiltered = (np.array(rc.rates(m, 0)) + rc.rates(m, 2)) / 2
                assert rc.decode(g, *unfiltered)["work"] == pytest.approx(t / 27)
                shifted = sum(rc.rates(m, n)[0] for n in (1, 3)) / 2
                assert unfiltered[0] - shifted > 0.00086
            after = weights @ np.array([rc.rates(m, n + 1) for n in rc.AGES])
            np.testing.assert_allclose(after, [p, o], rtol=0, atol=1e-13)


def test_two_algebras():
    data = rc.report()
    rows = data["cases"]
    saved = json.loads(rc.OUT.read_text())
    for a, b in zip(rows, saved["cases"], strict=True):
        assert a["odd_work_prediction"] == pytest.approx(
            float(F(a["field_work"])), abs=1e-13
        )
        for k in ("odd_slope", "full_slope", "odd_work_prediction"):
            assert a[k] == pytest.approx(b[k], rel=0, abs=1e-13)
        for arm in ("BK", "DL"):
            for key, val in a[arm].items():
                assert val == pytest.approx(b[arm][key], rel=0, abs=1e-13)
    minus, blank, plus = rows
    assert minus["BK"]["entropy"] == pytest.approx(plus["BK"]["entropy"], abs=1e-13)
    assert minus["odd_slope"] == pytest.approx(2 * blank["odd_slope"], abs=1e-13)
    assert 2 * blank["full_slope"] - minus["full_slope"] > 9.8e-6
    r = plus["BK"]["r"]
    assert minus["full_slope"] / blank["full_slope"] == pytest.approx(2 / (1 + r * r))
