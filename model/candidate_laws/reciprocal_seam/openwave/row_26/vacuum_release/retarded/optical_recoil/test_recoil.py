"""Independent optical recurrence, signed kernel and stopped-work checks."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.optical_recoil import (
    survey,
)

HERE = Path(__file__).parent
RAW = (HERE / "readings.json").read_bytes()
SAVED = json.loads(RAW)
LIGHT = json.loads((HERE / "light.json").read_bytes())


def test_signs_and_rest_adjustment():
    # Algebra control. Arbitrary waits and a large drift make both signs visible.
    rng = np.random.default_rng(7345)
    T, n, base, F = 35, 3, 4, 0.91
    k, dk = rng.normal(size=(2, n, 2))
    rows = [dict(kick=a, correction=b) for a, b in zip(k, dk, strict=True)]
    D, Y = rng.normal(scale=0.03, size=(2, T + 1, n, 6, 6))
    blocks = rng.normal(scale=0.08, size=(2, n, 6, 6, 5))
    raw, change = survey.reading((F, D, Y), blocks, T, base, rows)
    # Independent complex quadrature, expanding the hyperbolic functions.
    s = T - np.arange(T + 1)
    w = survey.mesh.window(s * survey.mesh.C / (2 * base))
    vis = np.zeros((n, 6), complex)
    rate = np.zeros_like(vis)
    for block in blocks:
        u, v, j, vq, jq = np.moveaxis(block, -1, 0)
        vis += (
            F
            / 4
            * (
                np.exp(2j * T * v) * np.cos(2 * T * j)
                + np.exp(2j * T * vq) * np.cos(2 * T * jq)
            ).mean(axis=1)
        )
        a = 2 * s[:, None, None, None] * u
        z = (np.sinh(12 * D) * np.cos(a) - 1j * np.cosh(12 * D) * np.sin(a)) * np.sin(
            12 * Y
        )
        rate -= F * np.einsum("t,trij->rj", w, z * np.exp(2j * T * v)) / 6

    def work(q, shift):
        impulse = (
            survey.AXES[:, None, :] * np.array([0, 1, -1, 2])[None, :, None] * np.pi
        )
        vec = (k + q * shift)[:, None, None, :] + impulse
        phase = np.exp(1j * (vec @ survey.STEPS.T))
        return 1 - np.einsum("rj,rmtj->rmt", vis + q * rate, phase).real / 6

    eps = 1e-5
    np.testing.assert_allclose(raw, work(0, dk), atol=1e-14, rtol=0)
    direct = (work(eps, dk) - work(-eps, dk)) / (2 * eps)
    fixed = (work(eps, 0) - work(-eps, 0)) / (2 * eps)
    np.testing.assert_allclose(change, direct, atol=1e-10, rtol=0)
    assert abs(change - fixed).max() > 1e-3


def test_saved_work_and_prediction():
    folder = HERE.parent / "release"
    recoil = (folder / "recoil.json").read_bytes()
    assert sha256(recoil).hexdigest() == SAVED["recoil_sha256"]
    assert (
        sha256((folder / "readings.json").read_bytes()).hexdigest()
        == SAVED["recipe_sha256"]
    )
    prior = {
        (run["steps"], tuple(row["pos"])): row
        for run in json.loads(recoil)["runs"]
        for row in run["rows"]
    }
    assert len(prior) == len(SAVED["rows"]) == 14
    phi = np.arange(3) * np.pi / 3
    design = np.column_stack([np.cos(phi) ** 2, np.sin(2 * phi), np.sin(phi) ** 2])

    def recover(raw):
        base, plus, minus, twice = np.array(raw).T
        assert abs(plus - minus).max() < 2e-12
        a, b, d = np.linalg.solve(design, (twice - base) / 8)
        return np.array([[a, b], [b, d]])

    for row in SAVED["rows"]:
        i, j = row["pos"]
        ref = prior.pop((row["release"], (i, j)))
        B = recover(row["work"])
        dB = recover(row["response"])
        np.testing.assert_allclose(B, ref["mobility"], atol=3e-14, rtol=0)
        assert np.linalg.eigvalsh(B).min() > 0.16
        r = np.array([i + j / 2, j * np.sqrt(3) / 2])
        R = np.linalg.norm(r)
        proj = np.stack([r, [-r[1], r[0]]])
        radial, tangential = np.diag(proj @ dB @ proj.T) / np.diag(proj @ B @ proj.T)
        np.testing.assert_allclose(
            [radial, tangential], [row["radial"], row["transverse"]], atol=3e-13, rtol=0
        )
        assert tangential < radial < 0
        J = radial - tangential
        assert abs(J * R / SAVED["coefficient"] - 1) < 0.00061
        assert abs(row["coarse_ratio"] - 1) < 0.00145
        acc = SAVED["double_visibility"] * J / (16 * R)
        assert abs(acc - row["predicted_acceleration"]) < 2e-15
        assert abs(ref["inward"] - row["observed_acceleration"]) < 6e-16
        assert abs(acc / ref["inward"] - 1) < 0.005
    assert not prior


def test_integer_lattice_pilot():
    assert LIGHT["work_sha256"] == sha256(RAW).hexdigest()
    ticks = len(LIGHT["returns"])
    assert LIGHT["nearest_hops"] > 2 * ticks + 4
    directions = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]
    x = np.zeros((2 * ticks + 3,) * 2, dtype=int)
    old = np.zeros_like(x)
    x[0, 0] = -6
    for d in directions:
        x[d] = 1
    for i, frame in enumerate(LIGHT["returns"]):
        assert LIGHT["denominator"][i] == 3 * 9**i
        assert frame == [x[0, 0], *(x[d] for d in directions)]
        # Integer form of B(t+1)=(2-L/9)B(t)-B(t-1), L the positive Laplacian.
        old, x = (
            x,
            12 * x + sum(np.roll(x, d, axis=(0, 1)) for d in directions) - 81 * old,
        )
    gains = np.array(LIGHT["returns"][0][1:]) / 3
    phi = np.arange(6) * np.pi / 3
    for key, factor in (("measured_ratio", 1), ("synthetic_ratio", 191 / 192)):
        if key == "synthetic_ratio":
            gains[::3] *= 127 / 128
        ratio = gains @ (np.cos(phi) ** 2) / (gains @ (np.sin(phi) ** 2))
        assert abs(ratio - factor) < 1e-14
    assert LIGHT["measured_ratio"] == "1" and LIGHT["synthetic_ratio"] == "191/192"


def test_flat_packet_counterexample():
    # Four classical momenta with equal energies, one scalar mass, no net current.
    p = np.array([[1, 0], [-1, 0], [0, 1], [0, -1]], float)
    E = np.sqrt(1 + (p * p).sum(axis=1))
    responses = []
    for w in (0.5, 0.75):
        weights = np.array([w, w, 1 - w, 1 - w]) / 2
        assert np.allclose(weights @ (p / E[:, None]), 0)
        B = np.eye(2) * (weights @ (1 / E)) - p.T @ np.diag(weights / E**3) @ p
        responses.append(B[0, 0] / B[1, 1])
    np.testing.assert_allclose(responses, [1, 5 / 7], atol=1e-14, rtol=0)
