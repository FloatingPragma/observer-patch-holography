"""Independent number-basis check of the local cosine and occupation."""

import json
from math import exp, factorial, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import cosm

data = json.loads(Path(__file__).with_name("camera.json").read_text())
m = data["arm_mean"]
alpha = complex(data["real"], data["imag"]) / 2
beta = sqrt(m - abs(alpha) ** 2)
for size in (32, 48):

    def coherent(d):
        return np.array(
            [exp(-abs(d) ** 2 / 2) * d**n / sqrt(factorial(n)) for n in range(size)]
        )

    def arm(sign):
        return np.outer(coherent(sign * alpha), coherent(sign * beta))

    x = np.diag(np.sqrt(np.arange(1, size)), 1)
    observable = cosm(data["cosine_frequency"] * (x + x.T))
    for name, psi in [
        ("dark", (arm(1) - arm(-1)) / 2),
        ("bright", (arm(1) + arm(-1)) / 2),
        ("marked", arm(1)),
    ]:
        p = np.vdot(psi, psi).real
        score = np.vdot(psi, observable @ psi).real / p
        one = (abs(psi[1, 0]) ** 2 + abs(psi[0, 1]) ** 2) / p
        expected = dict(
            dark=data["conditional_one"], bright=0, marked=data["definite_route_one"]
        )
        if (
            abs(one - expected[name]) > 1e-12
            or abs(score - data["trials"]["groups"][name]["prediction"]) > 1e-11
        ):
            raise ValueError(name)
        print(size, name, p, score, one)

    # A second spatial response would give nonzero Gram determinant.
    # Compare the one-count electric amplitudes in two orthogonal modes.
    forward, reverse = arm(1), arm(-1)
    pair = np.array([[q[1, 0], q[0, 1]] for q in [forward, reverse]])
    if np.linalg.norm(pair[0]) == 0 or not np.allclose(pair[0], -pair[1], atol=1e-14):
        raise ValueError("Route reversal")
    reference = pair.copy()
    reference[1] = [-pair[0, 1].conjugate(), pair[0, 0].conjugate()]
    for label, probe, expected_rank in [
        ("routes", pair, 1),
        ("orthogonal input", reference, 2),
    ]:
        gram = probe @ probe.conj().T
        if np.linalg.matrix_rank(gram, tol=1e-12) != expected_rank:
            raise ValueError(label)
        print(label, expected_rank, "determinant", np.linalg.det(gram).real)
