"""Accord. A finite exchange comparison, not a sphere simulation.

Compute coefficients of the joint unitary including feedback. No prescribed
clock drive or spectral multiplier enters the physical Hamiltonian.
"""

from functools import lru_cache
from math import cos, sin, pi
import json
from pathlib import Path
import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import expm_multiply

HERE = Path(__file__).resolve().parent


@lru_cache(None)
def swap(n, i, k):
    ix = np.arange(2**n).reshape((2,) * n).swapaxes(i, k).ravel()
    return sp.eye(2**n, format="csr")[ix]


def sign(n, i):
    return sp.diags(
        1 - 2 * ((np.arange(2**n) >> (n - 1 - i)) & 1), format="csr", dtype=float
    )


def clock(angle):
    return np.array([0, cos(angle), sin(angle), 0])


def star(m, j, upper):
    """Rotationally uniform preparation including all multiplicity spaces."""
    n = m + 1
    identity = sp.eye(2**n, format="csr")
    H = sum(swap(n, 0, i) for i in range(1, n))
    casimir = (3 * m / 4 - m * (m - 1) / 4) * identity + sum(
        swap(n, i, k) for i in range(1, n) for k in range(i + 1, n)
    )
    square = H - (m - 1) / 2 * identity
    assert sp.linalg.norm(square @ square - casimir - identity / 4) < 1e-12
    levels, vecs = np.linalg.eigh(casimir.toarray())
    space = vecs[:, np.isclose(levels, j * (j + 1))]
    energy, v = np.linalg.eigh(space.T @ (H @ space))
    nominal = energy.max() if upper else energy.min()
    psi = space @ v[:, np.isclose(energy, nominal)]
    assert np.linalg.norm(H @ psi - nominal * psi) < 1e-11

    def expectation(state, op):
        return float(np.vdot(state, op @ state).real / state.shape[1])

    probe = sign(n, 0) @ psi
    E = expectation(psi, H)
    W = expectation(probe, H) - E
    assert abs(W + 4 / 3 * (E - m / 2)) < 1e-12
    return psi, E, W


def gates(m):
    # C,T_1,...,T_m,E,e,B,b
    n = m + 5
    e = n - 4
    b = n - 2
    H = (
        sum(swap(n, 0, i) for i in range(1, m + 1))
        + swap(n, e, e + 1)
        + swap(n, b, b + 1)
    )
    V = swap(n, 0, e)
    U = swap(n, 0, b)
    Z = sign(n, b)
    S = swap(n, b, b + 1)
    current = 0.5j * (S @ Z - Z @ S)
    return H, V, U, Z, current


def jet(H, V, U, psi, time):
    """Taylor coefficients 1,e,b,eb,b² by one triangular evolution."""
    h = H - sp.eye(H.shape[0], format="csr") * H.diagonal().mean()
    g = sp.bmat(
        [
            [h, None, None, None, None],
            [V, h, None, None, None],
            [U, None, h, None, None],
            [None, U, V, h, None],
            [None, None, U, None, h],
        ],
        format="csr",
    )
    init = np.zeros((g.shape[0], psi.shape[1]), dtype=complex)
    init[: len(psi)] = psi
    states = np.split(expm_multiply(-1j * time * g, init, traceA=0.0), 5)

    def measure(operator):
        def elem(i, k):
            return float(np.vdot(states[i], operator @ states[k]).real / psi.shape[1])

        return np.array(
            [
                elem(0, 0),
                2 * elem(0, 1),
                2 * elem(0, 2),
                2 * (elem(0, 3) + elem(1, 2)),
                2 * elem(0, 4) + elem(2, 2),
            ]
        )

    np.testing.assert_allclose(measure(sp.eye(len(psi))), [1, 0, 0, 0, 0], atol=2e-10)
    return measure


def product(st, emitter, receiver):
    return np.kron(st, np.kron(clock(emitter), clock(receiver))[:, None])


def finite(H, V, U, psi, current, gain):
    # Double difference at positive settings. Each arm evolves autonomously.
    values = []
    for a, b in [(1, 1), (1, 0), (0, 1), (0, 0)]:
        h = H + gain * (a * V + b * U)
        out = expm_multiply(-1j * pi * h, psi)
        values.append(float(np.vdot(out, current @ out).real / psi.shape[1]))
    return dict(
        arms=values, mixed=(values[0] - values[1] - values[2] + values[3]) / gain**2
    )


def run(m=4):
    H, V, U, Z, current = gates(m)
    rows = []
    for j in range(1, m // 2 + 1):
        for upper in (False, True):
            st, E, W = star(m, j, upper)

            def arm(emitter=0, receiver=pi / 8, time=pi):
                return jet(H, V, U, product(st, emitter, receiver), time)

            main = arm()
            z = main(Z)
            y = main(current)
            x = cos(pi / 4)
            s = sin(pi / 4)
            gap = 2 * j + 1
            expected = -pi * s * W / (2 * (gap**2 - 4))
            reverse = arm(emitter=pi / 2)(current)[3]
            zero = arm(receiver=0)(current)[3]
            opposite = arm(receiver=-pi / 8)(current)[3]
            second = arm(time=2 * pi)
            twice = second(current)
            # The transient cos(nt) contributes to the imbalance at the first
            # return. It cancels at the second return for every integer j.
            transient = 4 * s * W / (gap**2 - 4) ** 2
            np.testing.assert_allclose(z[:4], [x, 0, 0, transient], atol=2e-10)
            np.testing.assert_allclose(second(Z)[:4], [x, 0, 0, 0], atol=2e-10)
            np.testing.assert_allclose(y[:4], [0, 0, 0, expected], atol=2e-10)
            np.testing.assert_allclose(
                [reverse, zero, opposite, twice[3]],
                [-expected, 0, -expected, 2 * expected],
                atol=2e-10,
            )
            data = {
                str(g): finite(H, V, U, product(st, 0, pi / 8), current, g)
                for g in (1.0, 0.125, 0.03125, 0.0078125)
            }
            row = dict(
                j=j,
                upper=upper,
                rank=st.shape[1],
                energy=E,
                work=W,
                imbalance=z.tolist(),
                current=y.tolist(),
                predicted=expected,
                emitter_reversed=reverse,
                receiver_reversed=opposite,
                unbiased_receiver=zero,
                two_cycles=twice.tolist(),
                second_imbalance=second(Z).tolist(),
                transient=transient,
                finite=data,
            )
            print(j, upper, round(E, 5), round(W, 6), y, twice[4], flush=True)
            rows.append(row)
    slopes = []
    for lo, hi in zip(rows[::2], rows[1::2], strict=True):

        def slope(key, idx, cycles):
            return (
                -(hi[key][idx] - lo[key][idx])
                / (hi["energy"] - lo["energy"])
                / (2 * cycles * pi * cos(pi / 4))
            )

        j = lo["j"]
        gain = slope("current", 3, 1)
        np.testing.assert_allclose(gain, -1 / (3 * ((2 * j + 1) ** 2 - 4)), atol=1e-10)
        slopes.append(
            dict(
                j=j,
                mixed=gain,
                receiver_only=slope("current", 4, 1),
                receiver_only_two_cycles=slope("two_cycles", 4, 2),
            )
        )
    return dict(
        targets=m,
        order=["base", "emitter", "receiver", "emitter_receiver", "receiver_squared"],
        rows=rows,
        clock_fraction_per_energy=slopes,
    )


if __name__ == "__main__":
    data = run()
    print(data["clock_fraction_per_energy"])
    HERE.joinpath("encounter.json").write_text(
        json.dumps(data, indent=2, allow_nan=False) + "\n"
    )
