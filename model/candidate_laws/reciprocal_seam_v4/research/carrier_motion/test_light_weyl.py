"""Independent sky integral and incidence, ordering and missing-mode controls."""

import json
from math import comb, exp

import numpy as np
import pytest

from . import light_weyl as w
from .test_motion import same, saved


def test_replay():
    same(json.loads(json.dumps(w.plan())), saved("light_weyl_plan"))
    result = w.make()
    same(json.loads(json.dumps(result)), saved("light_weyl"))
    assert result["lab_max_gap"] < 1.3e-7
    for data in result["results"].values():
        assert data["worst_prediction_error"] < 1.3e-7
        assert data["shift_radius"] < 4e-6
        assert data["loop_error"] < 1e-7
        assert max(abs(q + 0.003863) for q in data["ordered"]["3-4"]["observed"]) < 4e-7


def direct(home):
    # Independently integrate both transverse polarizations over the
    # full sphere rather than using spherical Bessel functions.
    xyz, axis = w.metric(home, "PVWXTZ")
    times = np.array([0.0, 0.0, 0.0, 0.0, 1.0, 0.5])
    nodes, weights = np.polynomial.legendre.leggauss(56)
    z, f = np.meshgrid(nodes, 2 * np.pi * np.arange(96) / 96)
    h = np.sqrt(1 - z * z)
    n = np.stack([h * np.cos(f), h * np.sin(f), z], axis=-1).reshape(-1, 3)
    e = np.stack([-np.sin(f), np.cos(f), 0 * f], axis=-1).reshape(-1, 3)
    b = np.cross(n, e)
    transverse = (e @ axis) ** 2 + (b @ axis) ** 2
    weight = transverse * np.tile(weights, 96) * (3 / (4 * 96))
    delay = (n @ xyz.T - times) / w.WIDTH
    assert np.max(abs(delay[:, None, :] - delay[:, :, None])) < 8
    gram = np.zeros((6, 6), complex)
    nodes, weights = np.polynomial.legendre.leggauss(80)
    for u, q in zip(5 * (1 + nodes), 5 * weights, strict=True):
        rows = np.exp(-1j * u * delay)
        gram += 2 * u**3 * q * exp(-u * u) * (rows.conj().T * weight) @ rows
    return gram


def test_full_sky_and_projection():
    # Cauchy's derivative bound on radius eight, Gaussian quadrature
    # remainder on [0,10] and the unit-filter tail.
    err = 10 * (10 / 8) ** 256 * 2 * 18**3 * exp(128) / (257 * comb(256, 128) ** 2)
    assert err < 1e-67 and 101 * exp(-100) < 4e-42
    frames = saved("local_axes")
    for name, home in frames["homes"].items():
        g = direct(home)
        np.testing.assert_allclose(w.gram(home, spare=True), g, atol=3e-12, rtol=0)
        rec = saved(w.PLAN)["records"][name]
        coeff = np.array(rec["held_out_Z"])[0]
        c = coeff[:5] + 1j * coeff[5:]
        v = np.r_[c, -1]
        np.testing.assert_allclose((g @ v)[:5], 0, atol=1e-11)
        assert abs(v.conj() @ g @ v - rec["residual_Z"]) < 1e-11
        assert 0.7479 < rec["residual_Z"] < 0.7481


def test_surface_bracket_without_a_gram_factor():
    chart = saved("phase_chart")["support"]
    # Direct edge orientation and the integer Gauss incidence determine
    # all commutators. No input from the Maxwell formula.
    inc = np.zeros((8, 6))
    for i, (_, j, k) in enumerate(chart["links"]):
        inc[i, j] += 1
        inc[i, k] -= 1
    assert np.linalg.matrix_rank(inc) == 5
    canonical = np.block([[np.zeros((8, 8)), inc], [-inc.T, np.zeros((6, 6))]])
    for lab, data in saved(w.PLAN)["records"].items():
        h = np.array(data["weights"])[:10]
        gram = 9 * h @ canonical @ h.T
        np.testing.assert_allclose(gram, w.sky_symplectic(data), atol=1e-12)
        seen = saved("light_weyl")["results"][lab]
        np.testing.assert_allclose(seen["loop_form"], gram, atol=1e-7)
        # The alternate common sign preserves every bracket and negates
        # every inferred signed reading. The pilot excludes that alignment.
        np.testing.assert_allclose(9 * (-h) @ canonical @ (-h.T), gram, atol=1e-12)
        assert min(abs(np.array(seen["shifts"][:10]) + data["forecast"][:10])) > 1e-4


def test_swapped_order_and_source_control():
    cal = saved(w.PLAN)
    raw = saved(w.RAW)
    for lab in "PW":
        data = raw["labs"][lab]
        z, v, changes, _ = w.direct(data)
        assert v > 0.91
        assert np.min(abs(changes[:10])) > 6e-5
        assert min(abs(np.angle(z[12] / z[13]))) > 0.003
        # A commuting comparison preserves each marginal and removes
        # the distinction between the two orders.
        data["records"][13] = data["records"][12]
        with pytest.raises(AssertionError):
            w.compare(raw, cal, lab)
    for lab in "PW":
        raw = saved(w.RAW)
        d = raw["labs"][lab]
        # Swapping only the source labels preserves every unlabelled sign.
        d["records"] = np.array(d["records"])[..., [2, 3, 0, 1]].tolist()
        with pytest.raises(AssertionError):
            w.compare(raw, cal, lab)


def test_vacuum_is_separate():
    # Unit variance on a Maxwell vacuum would imply exp(-gain²/2)
    # on every individual normalized packet, independent of mean shift.
    raw = saved(w.RAW)
    for d in raw["labs"].values():
        z = w.direct(d)[0]
        assert max(abs(abs(z[:10, 0]) - exp(-(w.GAIN**2) / 2))) > 0.07


def test_full_packet_from_one_extra_flux():
    ext = saved("light_weyl_extra")
    same(json.loads(json.dumps(w.extended_plan())), ext)
    cfg = saved("phase_chart")["support"]
    inc = np.zeros((len(cfg["field"]), len(cfg["areas"])))
    for m, (*_, i, j) in enumerate(cfg["field"]):
        inc[m, i] = 1
        if j >= 0:
            inc[m, j] = -1
    # Restrict the fifth and sixth flux to the same canonical time.
    taps = np.zeros((15, 6))
    for m, (_, i, j) in enumerate(cfg["links"]):
        taps[m, i] = 1
        taps[m, j] = -1
    taps[14] = -inc[:, 3] @ inc[:, :6] / 3
    flux = np.zeros_like(taps)
    flux[8:14] = np.eye(6)
    flux[14, 3] = 1
    b = 9 * (taps @ flux.T - flux @ taps.T)
    assert np.linalg.matrix_rank(b[:14, :14]) == 10 and np.linalg.matrix_rank(b) == 12
    for home, plan in ext["records"].items():
        basis = np.pad(
            np.array(saved(w.PLAN)["records"][home]["weights"])[:10], ((0, 0), (0, 1))
        )
        pair = np.array(plan["pair"])
        np.testing.assert_allclose(pair @ b @ basis.T, 0, atol=1e-13)
        np.testing.assert_allclose(pair @ b @ pair.T, [[0, 1], [-1, 0]], atol=1e-13)
        rows = np.vstack([basis[:5], plan["Z"][0], basis[5:], plan["Z"][1]])
        g = w.gram(saved("local_axes")["homes"][home], spare=True)
        np.testing.assert_allclose(
            rows @ b @ rows.T,
            np.block([[g.imag, g.real], [-g.real, g.imag]]),
            atol=1e-12,
        )
        meas = saved("light_weyl")["results"][home]
        assert (
            meas["Z_observed"][0] > 0.0019 and meas["full_Z"]["observed"][0] < -0.0016
        )
        assert meas["full_Z"]["radius"] < 4.1e-6
