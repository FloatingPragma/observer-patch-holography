"""Compare registered arrivals, analytic exchange, a held bit and the blind launch."""

import json
from math import pi

import numpy as np
import pytest

from . import visit_clock as v


@pytest.fixture(scope="module")
def measurements():
    return v.report()


def test_same_registered_histogram(measurements):
    saved = json.loads(v.OUT.read_bytes())
    assert saved["manifest_sha256"] == measurements["manifest_sha256"]
    cuts = [3, 4, 5, 6, 9, 10]
    reports = (
        (3, v.D),
        (4, v.G),
        (5, v.H),
        (5, v.G),
        (6, v.PORT_I),
        (9, v.G),
        (9, v.H),
        (10, v.H),
    )
    for old, new in zip(saved["panels"], measurements["panels"], strict=True):
        x = v.s.feature(v.s.CENTRE)
        norm = np.linalg.norm(x @ v.s.settings()) ** 2
        rates = np.array(new["sign_rates"])
        np.testing.assert_allclose(old["sign_rates"], rates, atol=3e-13, rtol=0)
        tag, j = new["tag"], new["j"]
        forms = v.s.panels(tag, j, cuts)
        for p, i in ((0, 0), (1, 1)):
            for ix, (cut, site) in enumerate(reports):
                m, z = forms[cut]
                actual = x @ (m[site] + (p - 1 / 3) * z[site] / 2) @ x / norm
                assert rates[0, i, ix] == pytest.approx(actual, abs=1e-13)
        for a, b in zip(old["trials"], new["trials"], strict=True):
            assert a["initial_odd"] == pytest.approx(b["initial_odd"], abs=1e-12)
            for key in ("native", "short"):
                assert a[key] == pytest.approx(b[key], abs=1e-12)


def test_one_bit_and_unlabelled_clock(measurements):
    for panel in measurements["panels"]:
        tag, j = panel["tag"], panel["j"]
        k = {4: 1, 5: 4}[tag]
        bank = np.array(panel["sign_rates"])
        for i, T in enumerate((1, v.SHORT)):
            expected = v.chance(tag, j, T)
            for rates in bank[i]:
                r = v.infer(rates)
                assert r["dg"] == pytest.approx(v.chance(tag, 6 - k, 1), abs=1e-13)
                assert r["first"] == pytest.approx(v.chance(tag, j, 1), abs=1e-13)
                assert r["gi"] == pytest.approx(v.chance(tag, 7 - k - j, 1), abs=1e-13)
                assert r["second"] == pytest.approx(expected, abs=1e-12)
                assert r["recorded"] == pytest.approx(expected, abs=1e-13)
                assert v.duration(tag, j, r["recorded"]) == pytest.approx(T, abs=1e-12)
                assert rates[2] > 0.0319
            # A single probability gives no unrestricted clock branch.
            assert v.chance(tag, j, pi / v.frequency(tag, j) - T) == pytest.approx(
                expected
            )
        assert v.chance(tag, j, 1) - v.chance(tag, j, v.SHORT) > 0.187
        # Disclosure of the sign changes the interference but not the rate.
        assert (
            abs(
                v.infer(bank[0, 0])["interference"]
                - v.infer(bank[0, 1])["interference"]
            )
            > 0.001
        )


def test_blind_crossing_and_sign_control(measurements):
    for panel in measurements["panels"][2:]:
        trial = panel["trials"][-1]
        assert 0.27 < trial["unmarked_s"] < 0.282
        assert trial["native"]["second"] is None and trial["short"]["second"] is None
        p = trial["initial_odd"]
        for arm, rows in zip(
            ("native", "short"), np.array(panel["sign_rates"]), strict=True
        ):
            pooled = np.array([1 - p, p]) @ rows
            assert abs((pooled[7] + pooled[8]) / 2 - pooled[6]) < 1e-13
            signed = np.array([p - 1, p]) @ rows
            recovered = (0.5 * (signed[7] + signed[8]) - signed[6]) / (
                signed[5] - signed[6]
            )
            assert signed[5] - signed[6] > 0.004
            assert recovered == pytest.approx(trial[arm]["recorded"], abs=1e-12)
