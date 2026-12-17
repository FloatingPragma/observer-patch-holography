"""Cross-check the designed clock on all matrix units and signed comparisons."""

import json

import numpy as np

from . import pace_clock as p

OUT = json.loads((p.c.w.HERE / "pace_clock.json").read_bytes())


def test_replay():
    got = p.generate()
    assert got["source"] == OUT["source"]
    assert got["global"] == OUT["global"]
    for key in ("kicked_held", "readings", "hit_lottery", "proposed_detector"):
        np.testing.assert_allclose(
            got["example"][key], OUT["example"][key], atol=2e-8, rtol=0
        )
    assert got["global"]["branches"] == 2100
    assert got["global"]["interval_boxes"]["monotone"] == 1
    x = got["example"]
    assert abs(x["kicked_held"][1] - x["stationary"][1]) > 0.025
    assert abs(x["kicked_held"][1] - x["kicked_opposite"][1]) > 0.019
    assert abs(x["forecast_23"][5] - x["opposite_23"][5]) > 0.19


def independent():
    _, _, _, labels = p.c.w.apparatus()
    slots = (labels == 1) / np.sqrt(20)
    u = slots.T @ p.c.w.calibrated_period() @ slots
    return u


def test_reference_as_delivered():
    u = independent()
    q = np.array(OUT["delay"]["weights"])
    assert abs(q.sum() - 1) < 1e-9 and q.min() > 0.00024
    hit = abs((u @ u)[:, 6]) ** 2
    ex = OUT["example"]
    raw = hit * np.array(ex["proposed_detector"])
    assert abs(raw.sum() - ex["acceptance"]) < 1e-10
    rho = np.diag(raw / raw.sum()).astype(complex)
    mixture = np.zeros_like(rho)
    for weight in q:
        mixture += weight * rho
        rho = u @ rho @ u.conj().T
    assert np.linalg.norm(mixture - u @ mixture @ u.conj().T) < 1e-9
    val, vectors = np.linalg.eigh(mixture)
    assert val.min() > 0.049
    # Modular action on all 49 matrix units, without assigning eigenvalue order.
    M = (vectors * np.exp(1j * ex["duration"] * np.log(val))) @ vectors.conj().T
    assert np.linalg.norm(np.kron(M, M.conj()) - np.kron(u.conj().T, u.T)) < 1e-6
    assert np.linalg.norm(np.kron(M, M.conj()) - np.kron(u, u.conj())) > 1
    kicked = []
    for h in range(7):
        pulse = np.eye(7, dtype=complex)
        pulse[h, h] = 1j
        probe = np.linalg.matrix_power(u, 3) @ pulse
        kicked.append((probe @ mixture @ probe.conj().T)[h, h].real)
    np.testing.assert_allclose(kicked, ex["kicked_prediction"], atol=1e-9, rtol=0)


def test_delay_and_dual():
    z, V = np.linalg.eig(independent())
    order = np.argsort(-abs(V[6]))
    f = np.array([abs(np.angle(z[order[i]] / z[order[j]])) for i, j in p.d.PAIRS])
    E = np.exp(1j * np.outer(f, np.arange(49)))
    assert np.max(abs(E @ OUT["delay"]["weights"])) < 1e-9
    assert (
        np.min(np.array(OUT["delay"]["dual"]) @ np.vstack([E.real, E.imag])[:, :48])
        > 0.000012
    )


def test_scale_and_marginal():
    W = np.array(OUT["hit_profiles"])
    phi = np.array(OUT["phase"])
    assert np.linalg.svd(W, compute_uv=False)[-1] > 0.008
    assert p.prepare(W, phi, 9.70)[0][-1] < 0
    phase = np.exp(1j * phi)
    for t, lift in ((10, p.FAST), (20, p.FAST), (100, p.FAST), (100, np.zeros(7))):
        hit, _ = p.prepare(W, phi, t, lift)
        assert hit.min() > 0 and abs(hit.sum() - 1) < 1e-10
        d = np.exp(1j * t * np.log(W.T @ hit)) * phase
        assert np.max(abs(d - d[0])) < 1e-8
    assert (
        np.linalg.norm(p.prepare(W, phi, 100)[0] - OUT["other_lift_100_lottery"]) > 0.10
    )
