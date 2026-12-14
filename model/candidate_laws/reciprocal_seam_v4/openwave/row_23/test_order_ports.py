"""Check full and restricted flight removal against the same held first-return trials."""

import json

import numpy as np

from . import order_ports as c

DATA = json.loads(c.OUT.read_bytes())
BETA = (1 + 1j) / 2


def test_replay():
    receipt = c.read()
    for key in receipt:
        if key not in ("native", "cut"):
            assert receipt[key] == DATA[key]
            continue
        for field, values in receipt[key].items():
            np.testing.assert_allclose(values, DATA[key][field], atol=1, rtol=0)
    assert DATA["native"]["swap"] == DATA["cut"]["swap"]
    np.testing.assert_allclose(
        DATA["native"]["symmetric"], DATA["cut"]["symmetric"], atol=1, rtol=0
    )


def test_direct_sweep_and_encounter_support():
    a, b, sweep, _ = c.pair.sweep()
    for cut in (False, True):
        u, v, w = c.guide(cut)
        np.testing.assert_allclose(v.conj().T @ v, c.EYE, atol=1e-13)
        np.testing.assert_allclose((a + b) @ v, w, atol=1e-13)
        d = BETA * c.EYE
        if cut:
            d[0, 0] = 0
        else:
            np.testing.assert_allclose(u, sweep, rtol=0, atol=1e-13)
        cross = w @ d @ v.conj().T
        stay = a + b - cross
        np.testing.assert_allclose(
            u, np.block([[stay, cross], [cross, stay]]), rtol=0, atol=1e-13
        )


def test_readings_predict_held_bins_and_locate_cut():
    for case in ("native", "cut"):
        row = DATA[case]
        beta = complex(*row["swap"]) / c.UNIT
        d = beta * c.EYE
        if case == "cut":
            d[0, 0] = 0
        restricted = []
        for j, phase in enumerate(c.PITCHES):
            z = c.R * phase
            g, k = (c.matrix(row[field][j]) for field in ("symmetric", "reversed"))
            assert min(np.linalg.svd(x, compute_uv=False)[-1] for x in (g, k)) > 0.233
            assert np.linalg.norm(c.residual(g, k, z) - d, 2) < 1.3e-6
            restricted.append((1 / k[1, 1] - 1 / g[1, 1]) / z)
            rate = row["held"][j] / c.UNIT
            error = abs(c.forecast(g, beta, z) - rate)
            if case == "native":
                assert error < 3e-9
                assert abs(c.forecast(g, beta, z, single=True) - rate) > 0.00022
            else:
                assert error > 0.002
                corrected = np.linalg.solve(c.EYE + z * g @ d, g)
                assert np.linalg.norm(corrected - k, 2) < 4e-7
        if case == "native":
            assert abs(restricted[0] - restricted[1]) > 0.53


def test_precision():
    # Per signed quadrature. Include the omitted tail in each flight.
    db = np.sqrt(2) * 1e-8
    eta = (11 * db + c.R**c.N) / (1 - c.R)
    assert eta < 4.31e-7
    assert 2 * eta / (c.R * 0.23**2) < 3.3e-5
    # Perturb (G^-1 + z beta EYE)^-1 using both resolvent identities.
    assert 1 / (1 / 1.71 - c.R * (0.71 * eta + 2 * db)) < 1.72
    dk = 1.72 * 1.71 * eta + c.R * 2.01 * 2 * db
    assert dk < 1.31e-6
    da = db + c.R * (0.71**2 * dk + 1.42 * db * 2 + 0.5 * 2**-23)
    assert da < 5e-7
