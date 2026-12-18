"""Cross the motion, price and reference measurements without sharing fits."""

import json

import numpy as np
import pytest

from . import bands, experiment as e, meters, reader as d
from .test_line import check_spectrum, spectrum


def test_repeated_delay_by_direct_average():
    rng = np.random.default_rng(99)
    u = np.linalg.qr(rng.normal(size=(6, 6))+1j*rng.normal(size=(6, 6)))[0]
    x = np.diag(np.arange(6)/15)
    for width in (1, 2, 13, 30):
        result = np.zeros_like(u)
        for t in range(width):
            p = np.linalg.matrix_power(u, t)
            result += p @ x @ p.conj().T
        np.testing.assert_allclose(meters.mean(u, x, width), result/width, atol=1e-14, rtol=0)


def test_exchange_price_on_each_sealed_order():
    # Independent generator derivative on every normalized mode for both
    # geodesics. Test the work identity before averaging over launches.
    for name, config in meters.line.runs():
        if "_" in name:
            continue
        groups = meters.line.sector(config).layers
        steps = meters.line.oph(config)
        u = np.eye(len(steps[0]))
        for g in steps:
            u = g @ u
        n = len(u)
        phase = np.exp(-1j*len(steps)*4*(n-1)/108)
        check_spectrum(u, phase)
        eig, v = np.linalg.eig(u/phase)
        v = v[:, np.argsort(-np.angle(eig))]
        total = np.zeros(n)
        for group, step in zip(groups, steps, strict=True):
            for edge in group:
                i = config["order"][edge]
                total += abs(v[i]-v[i+1])**2/2
            v = step @ v
        k, _, _ = spectrum(n)
        expected = 1-np.cos(k)/np.sqrt(1+np.sin(k)**2)
        np.testing.assert_allclose(total, expected, atol=1e-11, rtol=0)


def test_sign_and_static_counts():
    doc = json.loads(meters.OUTPUT.read_bytes())
    main = json.loads(e.OUTPUT.read_bytes())
    assert doc["openings"] == meters.register() and doc["trials"] == e.TRIALS
    assert doc["seed"] == meters.SEED
    for name, ref, odd in meters.probabilities():
        raw = doc["shots"][name]
        np.testing.assert_allclose(np.asarray(raw["reference"])[:, :2]/e.TRIALS, ref,
                                   atol=d.EPS, rtol=0)
        np.testing.assert_allclose(np.array(raw["signs"])/e.TRIALS, odd, atol=d.EPS, rtol=0)
        period = main["shots"][name]["period"]
        readings = d.compare_meters(raw, period)
        n = odd.shape[1]+1
        static, copy = readings["static"]
        assert abs(static-1/n) < 2*d.EPS and abs(copy) < 2*d.EPS
        k, omega, _ = spectrum(n)
        assert readings["frequency"][0] < omega[1] < readings["frequency"][2]
        for j, reading in enumerate(readings["work"], 1):
            action = np.pi/2*(1-np.cos(k[j])/np.sqrt(1+np.sin(k[j])**2))
            assert reading["phase"][0] < omega[j] < reading["phase"][2]
            assert reading["action"][0] < action < reading["action"][2]
            assert reading["phase"][2] < reading["action"][0]


def test_bands_and_held_nulls():
    doc = json.loads(bands.OUTPUT.read_bytes())
    assert doc["openings"] == meters.register() and doc["stops"] == list(bands.STOPS)
    assert doc["seed"] == bands.SEED and doc["trials"] == e.TRIALS
    _, omega, p = spectrum(12)
    z = np.exp(-1j*np.outer(bands.STOPS, omega)) @ p.T
    theory = np.stack((abs(z-1)**2, abs(z+1)**2), axis=-1)/4
    for name, exact in bands.probabilities():
        np.testing.assert_allclose(exact, theory, rtol=0, atol=1e-13)
        rows = np.array(doc["shots"][name])
        np.testing.assert_allclose(rows[:, :, :2]/e.TRIALS, exact, rtol=0, atol=d.EPS)
        w, slopes = bands.read(rows)
        assert np.all(w[:, 0] < omega[1:6]) and np.all(w[:, 1] > omega[1:6])
        assert slopes[0, 1] < 0.338 < 0.346 < slopes[2, 0]
        assert np.all(slopes[:-1, 1] < slopes[1:, 0])
        # Each of the two perturbed settings is held out of the inverse.
        for t in (5, 8):
            bad = rows.copy()
            bad[t, 0, 0] += e.TRIALS//100
            bad[t, 0, 1] -= e.TRIALS//100
            with pytest.raises(ValueError):
                bands.read(bad)


def test_decoder_accepts_a_common_mass_on_synthetic_records():
    k = np.arange(1, 6)*np.pi/12
    c, rest = 1.7, 1.5
    omega = np.sqrt(rest**2+(c*k)**2)-rest
    t = np.array(bands.STOPS)
    omega_read = []
    for value in omega:
        observation = np.cos(t*value)/15*(t % 2)
        interval = bands.decode(observation)
        assert interval[0] < value < interval[1]
        omega_read.append(interval)
    w = np.array(omega_read)
    # At both endpoints of each interval compare the inferred k²/Ω to
    # the affine law with slope 1/c².
    error = k[:, None]**2/w-(2*rest+w)/c**2
    assert np.all(error[:, 0] > 0) and np.all(error[:, 1] < 0)
