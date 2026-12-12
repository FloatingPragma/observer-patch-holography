"""Alternative field recurrence, optimal binary instrument and channel bounds."""

import json
from itertools import product
from math import exp, sqrt
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_04.private_signal import (
    measure as m,
)


def receipt():
    return json.loads((m.HERE / "result.json").read_bytes())


def test_replay():
    r = receipt()
    assert r == m.run()
    for z in r["trials"]:
        assert (
            z["relay_lower"] > r["score_upper"]
            and z["relay_lower"] < z["relay_exact"] < z["midpoint"]
        )
        for n, p, q, w, _, stop, late, loss in z["rows"]:
            assert max(abs(p), abs(q)) + w * r["moment_error"] / 4 < r["score_upper"]
            assert min(late, loss) > 1e-4 and ((stop > 1e-4) == (n > 0))


def test_first_difference_by_face_recurrence():
    # b=1 minus b=0, common steady charge locations and all launches.
    # No normal modes. The second and third signs apply to the same charge.
    t, C, area, D, _, _ = m.base.local.src.chart(1)
    source = t.seams.index((32, 70))
    receiver = t.seams.index((52, 56))
    C = C.toarray()
    impulse = np.zeros(len(t.seams))
    impulse[source] = 3
    grad = np.linalg.lstsq(D.toarray(), D @ impulse, rcond=None)[0]
    e = np.zeros((len(impulse), 3))
    e[:, 0] = grad - impulse
    phi = -2 * np.outer(C[source], [0, 1, 3])
    expected = np.array([[x[4] for x in row["rows"]] for row in receipt()["trials"]])
    idx = 0
    for n in range(max(m.WAITS) + 1):
        if n == m.WAITS[idx]:
            np.testing.assert_allclose(e[receiver], expected[:, idx], atol=1e-9, rtol=0)
            idx += 1
        phi -= C.T @ e / 3
        e += C @ (phi / area[:, None]) / 3
    assert idx == len(m.WAITS)


def test_binary_optimum_and_odd_component():
    for z in receipt()["trials"]:
        c = z["overlap"]
        states = np.array([[1, 0], [c, sqrt(1 - c * c)]])
        rho = np.einsum("ki,kj->kij", states, states)
        _, vectors = np.linalg.eigh(rho[0] - rho[1])
        p = abs(states @ vectors) ** 2
        # Best newly prepared amplitudes are posterior averages.
        positions = np.array([0, sqrt(z["distance"])])
        means = (positions @ p) / p.sum(axis=0)
        score = (p * (positions[:, None] - means) ** 2).sum() / 2
        assert abs(score - z["relay_exact"]) < 1e-10
        if z["kick"]:
            # Number expansion of the difference of two coherent kets.
            s = z["distance"] / 4
            weights = [exp(-s)]
            for n in range(1, 25):
                weights.append(weights[-1] * s / n)
            assert abs(weights[1] / sum(weights[1::2]) - z["span_one"]) < 1e-10
            assert z["one_transfer_lower"] > 0.95


def test_receiver_arbitrary_field_and_offset():
    # Mixed signals, unrelated steady offsets and a single added quantum
    # in a random normalized direction. No binary static distribution.
    rng = np.random.default_rng(404)
    Q, _ = np.linalg.qr(rng.normal(size=(53, 52)))
    A = Q[:, :26] + 1j * Q[:, 26:]
    G, w, P = m.base.design(A)
    a, b, x, u = rng.normal(size=(4, 26)) + 1j * rng.normal(size=(4, 26))
    u /= np.linalg.norm(u)
    M = G + 2 * np.outer(A @ u, (A @ u).conj()).real
    h = np.zeros(53)
    true = 1.0
    for offset, sign in product([-0.3, 0, 0.2], [-1, 1]):
        y = offset + 2 * (A @ (sign * x)).real
        h += y / 6
        M += np.outer(y, y) / 6
        true += np.linalg.norm(sign * x - a * offset / 0.5 - b) ** 2 / 6
    value, _ = m.read(P, w, 2 * (A @ a).real, 0.5, 2 * (A @ b).real, h, M)
    assert abs(value - true) < 1e-9


def test_coherent_qubit_robustness():
    # Pure loss through an actual beam splitter. Compute the fidelity
    # against the ideal echo for the superposition entangled to a qubit.
    for z in receipt()["trials"]:
        d = z["distance"]
        # Inputs at +/-sqrt(d)/2. Use the orthogonal even and odd cats,
        # entangled equally with orthogonal external reference labels.
        eta = (1 - 2 * sqrt(m.EPS / d)) ** 2
        signs = np.array([-1, 1])
        v = signs * sqrt(d) / 2

        def gram(x, y):
            return np.exp(-((x[:, None] - y) ** 2) / 2)

        h = gram(v, v)
        # Reference overlap matrix for a normalized maximally entangled test.
        B = np.linalg.inv(h) / 2
        overlaps = np.sum(B * gram(v, sqrt(eta) * v), axis=0)
        env = sqrt(1 - eta) * v
        fidelity = overlaps @ gram(env, env) @ overlaps
        assert 1 - z["qubit_loss_upper"] < fidelity < 1


def test_alternative_invisible_on_both_inputs():
    # Work in the mode of interest after removing any common displacement.
    # Reflect the orthogonal complement in a 24-number cutoff.
    for z in receipt()["trials"]:
        x = sqrt(z["distance"])
        amplitudes = np.array([-x / 2, x / 2]) if z["kick"] else np.array([0.0, x])
        states = [np.exp(-(amplitudes**2) / 2)]
        for i in range(1, 24):
            states.append(states[-1] * amplitudes / sqrt(i))
        Q, _ = np.linalg.qr(states)
        P = Q @ Q.T
        reflection = 2 * P - np.eye(24)
        np.testing.assert_allclose(reflection @ states, states, atol=1e-14)
        assert abs(P[1, 1] - z["span_one"]) < 1e-10
        assert abs(reflection[1, 1] ** 2 - z["exact_minimum"]) < 1e-10
        assert z["one_transfer_lower"] < z["exact_minimum"] < 1
