"""Receiver provenance, common gravity inequality and its boundary control."""

import numpy as np
from scipy.integrate import quad
from scipy.stats import chi2

from . import drive, optics, prospective, receiver
from .test_interior import saved


def test_frozen_power_and_receipts():
    key, _, design, info, tape = receiver.frozen()
    assert key == "L2-788093"
    ref = saved("receiver/reading")
    assert ref["key"] == key
    assert len(ref["arrivals"]["seals"]) == 320
    comparison = prospective.design(info, tape["lo"] - tape["hi"])
    np.testing.assert_allclose(comparison["weights"], design["weights"], atol=1.0e-8)
    np.testing.assert_allclose(comparison["expected"], design["expected"], atol=1.0e-8)
    fresh = receiver.run()
    for k in ("prices", "variance", "gap", "z", "lower"):
        np.testing.assert_allclose(fresh[k], ref[k], atol=1.0e-7)
    assert max(fresh["z"]) < receiver.LIMIT
    assert fresh["travel"]["hand"]["lower"] > 0.683
    assert fresh["arrivals"] == ref["arrivals"]


def test_every_optical_limit():
    report = saved("optics")
    rows = report["cases"]
    assert len(rows) == 137
    assert sum(r["cuts"] for r in rows.values()) == 14959
    assert {k for k, r in rows.items() if r["mass"] == 0} == {
        "L2-426093",
        "L2-460093",
        "L2-502093",
    }
    key, _, _, info, tape = receiver.frozen()
    cal = drive.scales(optics.kg.instrument(info))
    coeff = optics.factors(cal)
    one = optics.read(info, tape["lo"], tape["hi"], tape["close"], coeff)
    for name in ("mass", "curvature_drop", "boundary_threshold", "corrected_drop"):
        np.testing.assert_allclose(one[name], rows[key][name], atol=1.0e-9)
    for row in rows.values():
        total = 0.0
        for d, band in enumerate(row["bands"], start=1):
            assert band["check"] < 1e-9
            assert band["blank_tail"] > report["tail"]
            df = (2 * d + 1) * row["cuts"]
            lo = band["mean_power"][0]
            assert (lo > 0) == (chi2.sf(band["score"], df) < report["tail"])
            total += coeff[d - 1]["free_per_power"] * lo
        np.testing.assert_allclose(3 * total, row["boundary_threshold"], atol=1.0e-9)
        assert row["mass"] >= total


def test_arbitrary_radial_form_and_missing_monopole():
    cal = drive.scales(optics.kg.instrument(receiver.frozen()[3]))
    beta = cal[1]
    # Polynomial trials exercise both trace and arbitrary normalized
    # projection bounds without using the spectral derivation.
    for d, c in enumerate(optics.factors(cal), start=1):
        p = d + 2 * np.arange(7)
        n = p[:, None] + p
        trace = np.ones_like(n)
        norm = 1 / (n + 3)
        gradient = (np.outer(p, p) + d * (d + 1)) / (n + 1)
        for gain, price in [
            (0.0, c["wall"] * d / (d + 2 * beta / 3)),
            (2 * beta / 3, c["wall"]),
        ]:
            form = gradient + gain * trace
            assert np.linalg.eigvalsh(form - price * norm).min() > -1e-11
            assert np.linalg.eigvalsh(form - (d + gain) * trace).min() > -1e-11
    # r^2 + 3t^2 is smooth and has zero projection into the two measured
    # bands. At t=0 its bulk kinetic plus gradient term is positive.
    kinetic = quad(lambda r: 0.5 * (2 * r) ** 2 * r * r, 0, 1)[0]
    np.testing.assert_allclose(kinetic - 2 / 3, -4 / 15)
    assert kinetic > 0 and kinetic - 2 / 3 < 0
