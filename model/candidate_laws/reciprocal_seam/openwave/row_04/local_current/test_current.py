"""Independent inversions from signed records, c2 and Fock sums."""

from cmath import exp
import json
from math import factorial, sqrt
from fractions import Fraction as Q
import numpy as np
from . import measure as m
from . import capture as c

D = json.loads(m.FILE.read_bytes())
R = D["compact"]


def test_replay():
    m.check(m.run(), D, m.TOL)


def gram():
    data = json.loads(m.RAW.read_bytes())
    E = np.array(data["electric"])
    C = np.zeros((E.shape[1], len(data["corners"])))
    for i, j, z in data["incidence"]:
        C[i, j] = z
    return (
        C,
        np.array(data["corners"]) / 6,
        np.vectorize(lambda x: float(Q(x)))(E),
        data["idx"],
    )


def test_local_balance_and_front():
    C, A, E, idx = gram()
    assert np.all(E[0] == np.eye(len(C))[:, idx])
    B = np.zeros((len(A), 3))
    divergence = 0
    initial = abs(C).T @ E[0] ** 2 / 2
    times = np.full_like(initial, -1)
    for step, (left, right) in enumerate(zip(E, E[1:])):
        b = B - C.T @ left / (3 * A[:, None])
        energy = abs(C).T @ left**2 / 2 + A[:, None] * B * b
        assert np.max(abs(energy - initial + divergence)) < 1e-13
        assert np.max(abs(right - left - C @ b / 3)) < 1e-13
        assert np.min(energy - abs(C).T @ left**2 / 3) > -1e-14
        times[(energy > 1e-16) & (times < 0)] = step
        divergence += C.T @ ((right + left) * (abs(C) @ b) / 6)
        B = b
    for i, s in enumerate(D["front"]["sources"]):
        assert list(times[:, i]) == s["arrived"] == s["distance"]
        assert abs(float(Q(s["variation"])) - sum(1 / (9 * A[s["start"]]))) < 1e-14
        assert min(s["outside"][0]) == 0 < max(s["outside"][0])


def test_late_direct_steps():
    C, A, E, idx = gram()
    n = len(C)
    step = np.eye(n + len(A))
    step[n:, :n] = -C.T / (3 * A[:, None])
    step[:n] += C @ step[n:] / 3
    seed = np.vstack([E[0], np.zeros((len(A), 3))])
    for row in D["late"]:
        i, j = row["positions"]
        f = np.flatnonzero(C[idx[j]])
        pre = np.linalg.matrix_power(step, row["age"] - 1) @ seed[:, i]
        current = step @ pre
        after = step @ current

        def work(x, y):
            return (abs(C).T @ x[:n] ** 2 / 2 + A * x[n:] * y[n:])[f].sum()

        w = work(current, after)
        for tag, value in [
            ("share", w),
            ("voltage", (pre + current)[idx[j]] / 2),
            ("outward", w - work(after, step @ after)),
        ]:
            assert abs(row[tag] / c.U - value) < 2e-9
        assert abs(w - row["initial"] / c.U) > 0.01 and w < 0.4


def test_swapped_axes():
    T = np.vectorize(lambda x: float(Q(x)))
    P = T(R["pulses"])

    def read(axes):
        out = []
        for x, v, g, q, p in np.eye(5):
            for i, (a, b) in enumerate(axes):
                if i:
                    v -= 7 * x / 9
                    x += v
                v -= a * q + b * p
                q += b * (x + g)
                p -= a * (x + g)
            out.append([x, v, g, q, p])
        return np.array(out).T

    assert np.max(abs(read(P) - T(R["transfer"]))) < 2e-14
    assert np.max(abs(T(R["inverse"]) @ read(P)[3:] - np.eye(5)[:2])) < 2e-14
    for i in range(5):
        M = P.copy()
        M[i] = 0
        assert np.max(abs(read(M)[3:, 2:])) > 0.1


def test_number_and_phase():
    def ket(z):
        return np.array(
            [exp(-(abs(z) ** 2) / 2) * z**n / sqrt(factorial(n)) for n in range(20)]
        )

    for r in R["contacts"]:
        norm = sqrt(36 * 7 * r["N"] * c.NU)
        for w in r["patterns"]:
            a = r["X"] / norm
            u = c.R * w["other"] / norm
            v = u + (c.R - 1) * a
            left = ket(u)
            right = ket(v)
            overlap = np.vdot(left, right)
            for label, t in [("plain", -1 / 12), ("corrected", 0)]:
                psi = left - right * exp(1j * t) * abs(overlap) / overlap
                prob = (abs(psi) ** 2).sum()
                psi /= sqrt(prob)
                b = np.vdot(psi[:-1], np.sqrt(np.arange(1, len(psi))) * psi[1:])
                assert abs(b.real - (c.R * b).real) > 0.0337
                expected = [
                    prob / 8,
                    abs(psi[1]) ** 2,
                    (abs(left[1]) ** 2 + abs(right[1]) ** 2) / 2,
                ] + [(b * c.R**n).real for n in R["waits"]]
                assert np.max(abs(c.U * np.array(expected) - w[label])) < 0.51
            assert max(w["bare"]) < 0.06326 * c.U
    assert R["trials"]["lower"] > 0.918 * c.U and R["trials"]["upper"] < 0.027 * c.U
