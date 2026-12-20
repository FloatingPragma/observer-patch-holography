"""Independent quadratures and checks on all delivered Latch openings."""

import json
from math import pi

import numpy as np
import pytest
from scipy.special import spherical_jn

from . import beam, current, sky_flux, quiet_reference


def check_archive(new, saved):
    if isinstance(new, dict):
        assert new.keys() == saved.keys()
        for k, v in new.items():
            check_archive(v, saved[k])
    elif isinstance(new, list):
        for v, b in zip(new, saved, strict=True):
            check_archive(v, b)
    elif isinstance(new, float):
        assert new == pytest.approx(saved, abs=1e-7, rel=1e-8)
    else:
        assert new == saved


def test_receiver():
    data = sky_flux.report()
    check_archive(data, json.loads(sky_flux.OUT.read_text()))
    rows = list(data["cases"].values())
    assert len(rows) == 14 and sum(r["writes"] for r in rows) == 260
    assert [sum(v[k]["prefix_lower"] > 0 for v in rows) for k in ("load", "six")] == [
        5,
        9,
    ]
    assert min(v["transverse"] for v in rows) > 0.305
    for v in rows:
        assert v["max_gauss_error"] < 1e-7
        assert v["records"][0]["mean"] == [0] * 6
        assert v["records"][1]["ball_floor"] > 0
        assert v["cone_floor"] == pytest.approx(0.7 * v["six"]["power"])
        assert v["ball_floor"] >= v["load"]["power"] / 3 - 1e-8
        assert v["six"]["power"] >= v["six"]["prefix_lower"]


def test_scalar_reader_and_silent_control():
    _, _, i, t = next(sky_flux.inputs())
    mesh = current.layout(i)
    f = sky_flux.front._gains(mesh, sky_flux.read.words(i), t["lab"])

    def infer(tape, n):
        return sky_flux.meters(*(tape[k][:n] for k in ("lo", "hi", "close")), f[:n])

    m = infer(t, len(f))
    np.testing.assert_array_equal(infer(t, 4), m[:5])
    # Contrast a damaged closing and the old reading, using exactly the same gains.
    c = t["close"].copy()
    c[2, 61] += 0.01
    alt = infer(dict(t, close=c), 4)
    np.testing.assert_array_equal(alt[:3], m[:3])
    assert alt[3, 61] - m[3, 61] == pytest.approx(0.01)
    with pytest.raises(ValueError):
        infer(dict(t, lo=t["hi"]), 1)
    assert sky_flux.compare(np.zeros_like(m), m)["prefix_lower"] == 0


def test_window_and_photon_noise():
    x, w = np.polynomial.legendre.leggauss(90)
    L = beam.L
    r = (1 + x) * L / 2
    weight = w * L / 2 * 4 * pi * r * r * (L * L - r * r) / (2 * L)
    assert weight.sum() == pytest.approx(beam.volume())
    for z in (0.5, 1.0, 3.0, 10.0):
        signal = weight @ np.sinc(z * r / L / pi) / weight.sum()
        assert signal == pytest.approx(15 * spherical_jn(2, z) / z**2, abs=1e-12)
        assert signal == pytest.approx((w * L * beam.aperture(x * L)) @ np.cos(z * x))
    # Exact integral of j2^2/x through z from the telescoping recurrence.
    z = 120.0
    # Use an independent higher order quadrature for the oscillatory integral.
    y, v = np.polynomial.legendre.leggauss(220)
    u = z / 2 * (y + 1)
    j0, j1, j2 = (spherical_jn(k, z) for k in range(3))
    assert (v * z / 2) @ (spherical_jn(2, u) ** 2 / u) == pytest.approx(
        (1 - j0**2 - 3 * j1**2 - 2 * j2**2) / 12, abs=1e-11
    )
    V, a2 = beam.quantum_windows(64)
    assert V[0, 1] > 1 / pi**2
    N = 2 * a2 * np.eye(64) - V
    assert np.linalg.eigvalsh(N).min() > 3.0
    np.testing.assert_allclose((V + N) * 1.5 / a2, 3 * np.eye(64), atol=1e-13)
    with pytest.raises(ValueError):
        beam.quantum_windows(3, 0.5)


def sphere_rule():
    z, w = np.polynomial.legendre.leggauss(8)
    phi = 2 * pi * np.arange(16) / 16
    x = np.sqrt(1 - z[:, None] ** 2) * np.exp(1j * phi)
    return np.stack([x.real, x.imag, z[:, None] + 0 * x.real], axis=-1).reshape(
        -1, 3
    ), np.repeat(w, 16) / 32


def test_saturating_wave_and_flux():
    data = beam.report()
    check_archive(data, json.loads(beam.OUT.read_text()))
    tape = json.loads(sky_flux.OUT.read_text())["cases"]["202612919"]
    m = beam.mean(tape["records"][1]["mean"])
    L = beam.L
    n, omega = sphere_rule()
    z, w = np.polynomial.legendre.leggauss(10)
    r = (z + 1) * L / 2
    x = r[:, None, None] * n
    for shape, expected in (("quadratic", 21 / 20), ("constant", 5 / 3)):
        cut = beam.field(m, 0.0, x, shape)
        kernel = 4 * pi * r * r * w * L / 2 * (L * L - r * r) / (2 * L)
        M = np.einsum("r,n,rnij->ij", kernel, omega, cut) / beam.volume()
        np.testing.assert_allclose(M, m, atol=1e-12)
        energy = 0.5 * kernel @ (np.sum(cut**2, axis=(-2, -1)) @ omega)
        cone = beam.field(m, L - r[:, None], x, shape)
        null = np.sum(beam.incoming(cone, n) ** 2, axis=-1)
        a = w * L / 2 * L * r * (L - r)
        measured = a @ null
        np.testing.assert_allclose(measured, beam.deficit(m, n, shape), atol=1e-13)
        assert 4 * pi * (a * r * r / L**2) @ (null @ omega) == pytest.approx(energy)
        assert 4 * pi * measured @ omega == pytest.approx(
            beam.volume() * expected * np.sum(m * m)
        )
        # Different incoming profiles, same six-component time measurement.
        centre = beam.field(m, z * L, np.zeros((len(z), 3)), shape)
        np.testing.assert_allclose(
            np.einsum("i,ijk->jk", w * L * beam.aperture(z * L), centre), m, atol=1e-13
        )
    # Recompute the polynomial away from the centre by an angular plane integral.
    e, b = m
    rays = 1.5 * (e - (n @ e)[:, None] * n - np.cross(n, b))
    pt = np.array([0.05, -0.03, 0.02])
    profile = 7 / 8 * ((0.02 - L - n @ pt) / L) ** 2
    ref = np.stack([(omega * profile) @ rays, (omega * profile) @ np.cross(n, rays)])
    np.testing.assert_allclose(beam.field(m, 0.02, pt, "quadratic"), ref, atol=1e-12)


def test_quiet_cut():
    d = quiet_reference.report()
    assert d["regional_closing"]["all_single"] == "41/64"
    assert d["observed_11"] == dict(visits=[10, 8, 9], words=[28, 10, 12], sign=1)
    assert d["exterior_departures"] == {"10": "1/2", "3": "1/64", "9": "1/8"}
