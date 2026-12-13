"""Independent seam, pointer and overlap checks on the two appointments."""

import json
import math

import numpy as np
from scipy.integrate import quad
from scipy.special import eval_laguerre, j0

from . import study


def test_replay():
    assert study.run() == json.loads(study.FILE.read_bytes())


def test_pointer():
    # Average the binary sign with its actual phase rotation. J0 accounts
    # for the angular average at a fixed squared residual displacement.
    for residual in [0, 0.0001, 0.2, 0.9]:
        for n in [0, 1]:
            target = np.exp(-residual) * ([1, (1 - residual) ** 2][n])
            z = quad(
                lambda y: np.exp(-y)
                * eval_laguerre(n, y) ** 2
                * j0(2 * np.sqrt(y * residual)),
                0,
                96,
                epsabs=1.0e-14,
                epsrel=1.0e-13,
            )[0]
            assert abs(z - target) < 1e-12
    for n in [2, 3, 4]:
        for k in [0, 1]:
            z = quad(
                lambda y: np.exp(-y) * eval_laguerre(n, y) * eval_laguerre(k, y),
                0,
                96,
                epsabs=1.0e-14,
                epsrel=1.0e-13,
            )[0]
            assert abs(z) < 1e-12
    assert (
        abs(quad(lambda y: abs(1 - y) * np.exp(-y / 2), 0, np.inf)[0] - study.W1)
        < 1e-12
    )


def test_chart_and_controls():
    t, c, A, D, _, _ = study.receiver.local.src.chart(1)
    r = json.loads(study.FILE.read_bytes())
    f = c.toarray()
    k, U = np.linalg.eigh((f / np.asarray(A)) @ f.T)
    U, k = U[:, -26:], k[-26:]
    nu = np.sqrt(k * (1 - k / 36))
    phi = np.arccos(1 - k / 18)
    slots = study.receiver.SLOTS
    receiver = t.seams.index((52, 56))
    sites = [t.seams.index(tuple(x)) for x in r["contacts"]]
    gradient = D.toarray().T @ np.linalg.pinv((D @ D.T).toarray()) @ D.toarray()
    np.testing.assert_allclose(
        3 * gradient[receiver, sites],
        np.array(r["steady"]) / r["unit"],
        atol=1e-12,
        rtol=0,
    )
    frame = U[receiver] * np.sqrt(9 * k / nu) * np.exp(-1j * np.outer(slots, phi))
    inverse = np.linalg.solve(
        np.column_stack([np.ones(53), frame.real, -frame.imag]), np.eye(53)
    )
    assert np.max(abs(inverse[1:]).sum(1)) < r["weight_ceiling"]
    A, B = U[sites] / (2 * np.sqrt(nu))
    for item in r["rows"]:
        n = item["age"]
        signed = 3 * gradient[receiver, sites] + 3 * U[sites] @ (
            U[receiver] * (np.cos(n * phi) - k / (6 * nu) * np.sin(n * phi))
        )
        np.testing.assert_allclose(
            signed, np.array(item["trace"]) / r["unit"], atol=1e-12, rtol=0
        )
        q = np.exp(-1j * n * phi)
        for i in range(2):
            for tag, z in [
                ("stopped", 1),
                ("late", q * np.exp(-1j * phi)),
                ("parity", q),
            ]:
                worst = 0
                for idx, j in enumerate(r["line_samples"]):
                    prob = 0
                    for x, y in [(0, 0), (0, 1), (1, 0), (1, 1)]:
                        u = -q if tag == "parity" and x == y == 0 else z
                        p = abs((A * x + B * (y - i)) * (u - q)) ** 2
                        marginal = np.exp(-p)
                        if j:
                            marginal[j - 1] *= (1 - p[j - 1]) ** 2
                        prob += sum(1 - marginal) / 4
                    worst = max(worst, abs(prob - item[tag][i][idx] / r["unit"]))
                assert worst < 1e-11


def test_span_reflection():
    # Explicit Gram projection onto the forward code plus the displaced vacuum.
    d = json.loads(study.charges.FILE.read_bytes())
    r = json.loads(study.FILE.read_bytes())
    p = np.array(d["cases"][1]["displacement_power"]) / d["unit"]
    b = np.sqrt(p)
    c = np.exp(-sum(p) / 2)
    u = c * np.r_[1, -b]
    G = np.eye(28)
    G[:27, 27] = u
    G[27, :27] = u
    assert np.linalg.eigvalsh(G).min() > 0
    R = c * np.vstack([b, np.eye(26) - np.outer(b, b), np.zeros(26)])
    lift = np.linalg.solve(G, R)
    survive = (2 * np.diag(lift.T @ R) - 1) ** 2
    np.testing.assert_allclose(
        survive, np.array(r["reflected"]) / r["unit"], rtol=0, atol=5e-10
    )
    passed = sum(u**4) + (1 - u @ u) ** 2
    assert abs(passed - r["forward_relay"] / r["unit"]) < 1e-11
    assert min(abs(u)) > 0.00121 and min(np.diag(R.T @ R)) > 0.9578
    eps = r["score_ceiling"] / r["unit"]
    err = 2 * math.sqrt(eps)
    shift = 2 * (2 * err + err**2) / min(abs(u))
    fail = (math.sqrt(shift) + math.sqrt(27) * err) ** 2
    assert fail < r["code_loss"] / r["unit"] < 0.052
    low = (
        math.cos(
            2 * math.acos(math.sqrt(min(np.diag(R.T @ R)))) + math.asin(math.sqrt(fail))
        )
        ** 2
    )
    assert low > r["held_lower"] / r["unit"] > 0.64


def test_hidden_rotation_and_noise():
    d = json.loads(study.charges.FILE.read_bytes())
    r = json.loads(study.FILE.read_bytes())
    unit = r["unit"]
    p = np.array(d["cases"][1]["displacement_power"]) / unit
    coeff = np.sqrt(p)
    omega = np.array(d["angles"]) / unit
    k = 36 * np.sin(omega / 2) ** 2
    changed = coeff * (np.exp(1j * k / (9 + k)) - 1)
    for z, tag in [(changed, "hidden_phase"), (coeff, "matched_means")]:
        vacuum = np.exp(-abs(z) ** 2)
        for j in range(27):
            good = vacuum.copy()
            if j:
                good[j - 1] *= (1 - abs(z[j - 1]) ** 2) ** 2
            assert abs(sum(1 - good) - r[tag][j] / unit) < 1e-10
    eps = r["score_ceiling"] / unit
    limits = np.array(r["amplitude_upper"]) / unit
    assert max(limits) < 0.026
    np.testing.assert_allclose(
        np.exp(-p * (limits / 2) ** 2), 1 - 4 * eps, rtol=0, atol=1e-15
    )
