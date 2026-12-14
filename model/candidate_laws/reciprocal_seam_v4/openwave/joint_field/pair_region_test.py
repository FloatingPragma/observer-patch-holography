"""Independent phase launches and checks on the quantum modular comparison."""

import json
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

from . import pair_region as m
from . import sphere_field as sf


@pytest.fixture(scope="module")
def data():
    chart, link, base = sf.sphere_input.prepare()
    out, wave = sf.coordinates(chart, chart.index[link])
    mu = base[out["active_index"]]
    out.update(sf.evolve(wave, mu, cap=7))
    rates, cal = m.response(out, mu)
    return out, mu, rates, cal


def test_receipt_and_original_arms(data):
    out, mu, rates, cal = data
    saved = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
    assert saved["source"] == sf.sphere_input.read()
    lower = m.response(out, mu, degree=12)[0]
    for key, rows in rates.items():
        np.testing.assert_allclose(rows, saved["first"][key], rtol=0, atol=3e-12)
        np.testing.assert_allclose(rows, lower[key], rtol=0, atol=3e-12)
    for key, values in cal.items():
        for label, value in values.items():
            np.testing.assert_allclose(
                value, saved["reference"][key][label], rtol=0, atol=3e-12
            )
    for key, value in m.compare(rates).items():
        np.testing.assert_allclose(value, saved["comparisons"][key], rtol=0, atol=3e-12)
    # First six preparations, using the four-direction Fock export.
    mu = out["mean"][1]
    second = out["cov_change"][1] + mu[:, :, None] * mu[:, None, :]
    np.testing.assert_allclose(
        sf.field_energy(out)[1].sum(axis=1), rates["energy"][:6], rtol=0, atol=1e-12
    )
    np.testing.assert_allclose(mu[:, -1], rates["tip"][:6], rtol=0, atol=1e-12)
    for pair, label in [(m.PAIR, "pair"), (m.NEIGHBOUR, "near")]:
        rows, _, _ = m.reader(out, pair)
        mat = rows @ out["transform"][1]
        gram = np.einsum("ij,ajk,ik->ai", mat, second, mat)
        np.testing.assert_allclose(gram, rates[label][:6, :3], rtol=0, atol=1e-12)


def test_centre_and_canonical_pair(data):
    out, _, rates, cal = data
    rows, _, _ = m.reader(out, m.PAIR)
    q, p = np.split(rows, 2, axis=1)
    np.testing.assert_allclose(
        q @ p.T - p @ q.T, [[0, 1, 0], [-1, 0, 0], [0, 0, 0]], rtol=0, atol=1e-13
    )
    nu = out["omega"]
    vacuum = (rows * np.r_[1 / (2 * nu), nu / 2]) @ rows.T
    c = cal["pair"]
    np.testing.assert_allclose(
        vacuum, np.diag([c["x"], c["y"], c["centre"]]), rtol=0, atol=1e-13
    )
    assert 0.5048 < c["symplectic"] < 0.5049
    # Z has zero coefficient on both the incoming p kick and terminal write.
    _, mat = m.first(out)
    assert np.max(abs(rows[2] @ mat[:, 1:])) < 1e-13
    assert np.max(abs(rates["pair"][:, 2])) < 1e-13
    assert rates["near"][4, 2] > 0.015
    link = out["curl"][123]
    lap = out["curl"].T @ out["curl"]
    assert link[40] == -link[41] == 1
    assert lap[40, 40] == lap[41, 41] == 6
    np.testing.assert_allclose(
        (lap @ (link / out["area"]))[[40, 41]], [7, -7], rtol=0, atol=1e-13
    )


def test_held_phases(data):
    out, mu, rates, _ = data
    results = m.compare(rates)
    # Direct one-mode Fock propagation of the settings picked by the panel.
    n = 16
    a = np.diag(np.sqrt(np.arange(1, n)), 1)
    z, p = a + a.T, 1j * (a.T - a)
    tip = np.diag([0, 1])
    sigma, mat = m.first(out)
    gen = np.kron(sf.G * np.array([[1, -1], [-1, 1]]), np.eye(n))
    gen += np.kron(tip, ((9 + 6 * mu) * np.eye(n) + 6 * sigma * z) / 108)
    u = expm(-1j * gen)[:, [0, n]]
    rows, weights, _ = m.reader(out, m.PAIR)
    v = rows[:2] @ mat
    h = (
        mat.T
        @ (np.r_[out["omega"] ** 2, np.ones_like(out["omega"])][:, None] * mat)
        / 2
    )

    def launch(direction):
        word = np.array([1, complex(*direction)]) / np.sqrt(2)
        y = (u @ word).reshape(2, n)
        signs = np.stack([y @ z.T, y @ p.T, tip @ y]).reshape(3, -1)
        gram = (signs @ signs.conj().T).real - np.diag([1, 1, 0])
        return np.array(
            [np.sum(h * gram), weights @ np.diag(v @ gram @ v.T), gram[2, 2]]
        )

    for sign, key in [(1, "positive"), (-1, "negative")]:
        val = launch(sign * np.array(results["equal_energy_phase"]))
        np.testing.assert_allclose(val, results[key], rtol=0, atol=1e-12)
    w = results["fraction"]
    mixed = (launch([1, 0]) + launch([-1, 0])) / 2
    active = (1 - w) * mixed + w * launch(results["charge_phase"])
    np.testing.assert_allclose(active, results["active"], rtol=0, atol=1e-12)
    np.testing.assert_allclose(active[::2], results["parked"][::2], rtol=0, atol=1e-12)
    assert active[1] - results["parked"][1] > 0.00141


def test_resolution(data):
    _, _, rates, cal = data
    results = m.compare(rates)
    e, k, p = np.array(results["panel"])
    norm = np.linalg.norm
    assert sum(cal["pair"]["weights"]) < 7.36
    # 1e−5 per square and per tip rate. Exact reference, alpha < .07.
    de, dk, dp = 0.00005, 0.00011, 0.000015
    assert np.sqrt(2) * 1e-5 * 3.14 < de and np.sqrt(2) * 1e-5 * 7.36 < dk
    determinant = abs(np.linalg.det([e, k])) - de * norm(k) - dk * (norm(e) + de)
    assert 2 * determinant / (norm(e) + de) > 0.0056
    v = m.orthogonal(p)
    dv = 2 * dp / norm(p)
    uncertainty = de + dv * norm(e)
    w = results["fraction"]
    dw = (2 * 3.14e-5 + w * uncertainty) / (abs(e @ v) - uncertainty)
    assert dw < 0.004
    err = 2 * 7.36e-5 + dw * abs(k @ v) + (w + dw) * (dk + dv * norm(k))
    assert results["active"][1] - results["parked"][1] - err > 0.001
