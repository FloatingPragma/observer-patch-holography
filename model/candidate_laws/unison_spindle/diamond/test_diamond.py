"""Independent integrations and tests on real delivered L2 measurements."""

import json

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import spherical_jn
from scipy.stats import norm

from . import capacity as cap, fair, history, records as r, trial, vacuum as vac


def load(name):
    return json.loads((r.HERE / (name + ".json")).read_bytes())


@pytest.fixture(scope="module")
def delivery():
    key, _, _, info, tape = r.receiver.frozen()
    inst, mean, linear, obs, _ = r.read(info, tape)
    return key, info, tape, inst, mean, linear, obs


def test_fourier(delivery):
    cal, detectors = trial.prepare(delivery[3])
    grid, wt = np.polynomial.legendre.leggauss(20)
    k = (np.arange(900)[:, None] + (grid + 1) / 2).ravel()
    for _, _, cert in detectors:
        p = cert["profile"]
        ell = p["d"]
        transform = 8 * p["c"] * spherical_jn(ell + 3, k) / k**3
        for z in (0.42, 3.5, 9.3):
            direct = vac.integrate(
                lambda x: p["c"]
                * x ** (ell + 2)
                * (1 - x * x) ** 2
                * spherical_jn(ell, x * z)
            )
            assert direct == pytest.approx(
                8 * p["c"] * spherical_jn(ell + 3, z) / z**3, abs=1.0e-12
            )
        base = k * transform**2 * np.tile(wt / 2, 900) / np.pi
        for j, matrix in enumerate(vac.lags(p, cal[0], 3)):
            phase = k * j * cal[0]
            c = base @ np.cos(phase)
            u = -(k * base) @ np.sin(phase)
            v = (k * k * base) @ np.cos(phase)
            np.testing.assert_allclose(matrix, [[c, -u], [u, v]], atol=1.0e-7, rtol=0)


def test_prefix(delivery):
    _, info, tape, inst, mean, _, _ = delivery
    layout = {k: info[k] for k in r.drive.LAYOUT}
    for n in (1, 5):
        _, _, data, _ = r.forecast(layout, tape["lo"][:n] - tape["hi"][:n])
        pred = np.einsum("tij,jki->tkj", data, r.instrument(r.drive.scales(inst)))
        np.testing.assert_allclose(pred, mean[:n], atol=1.0e-11)
    assert "seed" not in info
    with pytest.raises(ValueError):
        r.forecast(dict(layout, seed=0), tape["lo"][:1] - tape["hi"][:1])


def test_joint_measurement(delivery):
    key, _, _, inst, mean, linear, obs = delivery
    expected = load("trial")["cases"][key]
    _, detectors = trial.prepare(inst)
    for name, kappa in trial.MODELS.items():
        score = det = 0.0
        for ell, (sigma, noise, cert) in enumerate(detectors, 1):
            assert 0 < cert["maximum"] < cert["bound"]
            assert cert["primitive_slack"] < 0 < cert["exact_slack"]
            K = np.eye(len(noise)) + kappa * noise
            L = np.linalg.cholesky(K)
            det += 2 * (2 * ell + 1) * np.log(L.diagonal()).sum()
            mu = {"linear": linear, "zero": 0.0}.get(name, mean)
            z = ((obs - mu)[:, :, r.kg.band(ell)] / sigma[None, :, None]).reshape(
                len(L), -1
            )
            score += np.sum(np.linalg.solve(L, z) ** 2)
            np.linalg.cholesky(np.eye(len(noise)) - r.kg.ACTION * noise)
        row = expected["scores"][name]
        assert score == pytest.approx(row["squared"], rel=1.0e-8)
        assert det == pytest.approx(row["logdet"], rel=1.0e-8, abs=1.0e-10)


def test_binary():
    for d in (0.0, 0.02, 0.13, 0.25, 0.5):
        ref = quad(
            lambda z: norm.pdf(z) * (np.log(2) - np.logaddexp(0, -2 * d * (d + z))),
            -11,
            11,
        )[0]
        assert fair.information(d * d) == pytest.approx(ref, abs=2.0e-12)


def test_opposite_and_noise(delivery):
    key, info, tape, inst, *_ = delivery
    archive = json.loads((r.drive.HERE / "optics.json").read_bytes())
    trial.verify_power(inst, tape, archive["cases"][key])
    gain, d = fair.terminal(info, tape)
    target = load("fair")["cases"][key]
    for results in (
        fair.signals(inst, tape, gain, d),
        fair.response(info, inst, tape, gain, d),
    ):
        for k, z in results.items():
            if k != "null":  # degenerate angular bases can change the rotation
                assert z == pytest.approx(target[k], rel=1.0e-7, abs=1.0e-8)
    angle = -2 * r.kg.H * d[1] @ (inst["C"] * inst["sgn"])
    V = inst["V"][:, :8] * inst["sgn"][:, None]
    a = np.broadcast_to(angle, (4, len(angle)))
    bare = np.broadcast_to(np.eye(4)[:, None, :], (4, len(angle), 4))
    turned = fair.turn(bare, a)

    def A(x):
        return (((2 * x[:, :, 1] - 3 * x[:, :, 3]) / 5)[:, :, None] * V).reshape(-1, 8)

    R = np.column_stack((A(bare), A(turned)))
    C, _ = cap.instruments(inst, angle[None, :])
    np.testing.assert_allclose(3 * R.T @ R, C[0, 8:, 8:], atol=1.0e-12)
    np.testing.assert_allclose(fair.turn(turned, -a), bare, atol=1.0e-12)
    z = cap.read(info, tape)
    h = history.bounds(history.read(info, tape))
    for k in cap.METHODS:
        for j in (0, 1):
            assert z[k][j] == pytest.approx(
                load("capacity")["cases"][key][k][j], rel=1.0e-7, abs=1.0e-8
            )
        assert h[k] == pytest.approx(
            load("history")["cases"][key][k], rel=1.0e-7, abs=1.0e-8
        )


def test_scope():
    trial_book = load("trial")
    cases = trial_book["cases"]
    assert (
        cases.keys() == load("fair")["cases"].keys() == load("capacity")["cases"].keys()
    )
    assert len(cases) == 137
    assert sum(z["n"] for z in cases.values()) == 77688
    assert sum(z["bounds"]["cuts"] for z in cases.values()) == 14959
    assert sum(z["bounds"]["relative"] > 0 for z in cases.values()) == 134
    archive = json.loads((r.drive.HERE / "optics.json").read_bytes())
    assert archive["cases"].keys() == cases.keys()
    assert len(load("history")["cases"]) == 168
    assert set(load("history")["cases"]) == cases.keys() | set(history.prospective.KEYS)
    for k in cap.METHODS:
        for row in load("capacity")["groups"].values():
            for one in row[k]:
                assert one["ceiling"] < one["lower"] < 1 < one["upper"]
    for z in cases.values():
        assert z["scores"]["field"]["small_tail"] > trial.TAIL
        assert z["scores"]["primitive"]["small_tail"] < trial.TAIL
