"""Seven hands. Keep the charge of the pair, and evolve the full joint unitary.

No postselection. Compare with leakage when the bridge is unrestricted.
Independent of the two-clock expansion in encounter.py.
"""

from math import pi
import json
import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import expm_multiply

if __package__:
    from .encounter import HERE, swap, sign, star
else:
    from encounter import HERE, swap, sign, star


def ops(m, k, locked):
    n = m + 3
    i = sp.eye(2**n, format="csr")

    def cost(a, b):
        return i - swap(n, a, b)

    B = m + 1
    free = sum(cost(0, a) for a in range(1, m + 1)) + k * cost(B, B + 1)
    Z = sign(n, B)
    projector = (i - Z @ sign(n, B + 1)) / 2
    v = cost(0, B)
    if locked:
        v = projector @ v @ projector
        assert sp.linalg.norm(v - projector @ (i - sign(n, 0) @ Z) / 2) < 1e-13
        assert sp.linalg.norm(free @ projector - projector @ free) < 1e-13
    # Conventional Pauli Y on |up down>,|down up>. dZ/dt = -2k Y at g=0.
    Y = 0.5j * (swap(n, B, B + 1) @ Z - Z @ swap(n, B, B + 1))
    return free, v, projector @ Z, Y, i - projector


def column(st, angle, phase):
    pair = np.array([0, np.cos(angle), np.sin(angle) * np.exp(1j * phase), 0])
    return np.kron(st, pair[:, None])


def series(ops, psi, T):
    H, V, Z, Y, outside = ops
    d = H.shape[0]
    H = H - H.diagonal().mean() * sp.eye(d)
    # An overall phase from the bridge can be discarded as well.
    gen = sp.bmat([[H, None, None], [V, H, None], [None, V, H]], format="csr")
    src = np.zeros((3 * d, psi.shape[1]), complex)
    src[:d] = psi
    w = np.split(expm_multiply(-1j * T * gen, src, traceA=0.0), 3)

    def coeff(op):
        def b(i, j):
            return float(np.vdot(w[i], op @ w[j]).real / psi.shape[1])

        return np.array([b(0, 0), 2 * b(0, 1), b(1, 1) + 2 * b(0, 2)])

    np.testing.assert_allclose(coeff(sp.eye(d)), [1, 0, 0], rtol=0, atol=2e-10)
    return np.array([coeff(Z), coeff(Y), coeff(outside)])


def reading(ops, psi, T, g):
    H, V, Z, Y, outside = ops
    # Independent full spectral calculation at nonzero bridge strength.
    levels, v = np.linalg.eigh((H + g * V).toarray())
    vpsi = v @ (np.exp(-1j * T * levels)[:, None] * (v.T @ psi))
    return np.array(
        [float(np.vdot(vpsi, o @ vpsi).real / psi.shape[1]) for o in [Z, Y, outside]]
    )


def phase(row, k, T):
    z, y = row[0, 0], row[1, 0]
    assert z * z + y * y > 0.1
    return float((z * row[1, 2] - y * row[0, 2]) / (z * z + y * y) / (2 * k * T))


def test(m=4):
    checks = []
    for k, locked in [(1, True), (2, True), (1, False)]:
        mat = ops(m, k, locked)
        for j in range(1, m // 2 + 1):
            n = 2 * j + 1
            arms = []
            for high in (False, True):
                st, S, w = star(m, j, not high)
                energy = m - S
                work = -w
                samples = []
                predicted = (
                    1 + work / (n if high else -n) * n**2 / (n**2 - 4 * k * k)
                ) / (8 * k * k)
                for theta, phi in [(0, 0), (pi / 8, 0), (-pi / 8, 0), (pi / 6, pi / 3)]:
                    psi = column(st, theta, phi)
                    T = 2 * pi
                    result = series(mat, psi, T)
                    gain = phase(result, k, T)
                    if locked:
                        np.testing.assert_allclose(gain, predicted, atol=2e-10, rtol=0)
                        np.testing.assert_allclose(result[2], 0, atol=1e-11)
                        np.testing.assert_allclose(result[:, 1], 0, atol=1e-11)
                        np.testing.assert_allclose(
                            result[0, 0] * result[0, 2] + result[1, 0] * result[1, 2],
                            0,
                            atol=2e-10,
                        )
                    samples.append(
                        dict(
                            theta=theta, phi=phi, taylor=result.tolist(), fraction=gain
                        )
                    )
                start = column(st, 0, 0)
                other = series(mat, start, pi)
                values = []
                for g in (1.0, 0.25, 0.125, 0.03125, 0.0078125):
                    z, y, loss = reading(mat, start, 2 * pi, g)
                    values.append(
                        dict(
                            g=g,
                            z=z,
                            y=y,
                            loss=loss,
                            fraction_per_g2=float(
                                np.arctan2(y, z) / (4 * pi * k * g**2)
                            ),
                        )
                    )
                arms.append(
                    dict(
                        energy=energy,
                        work=work,
                        rank=st.shape[1],
                        at_pi=other.tolist(),
                        at_two_pi=samples,
                        finite=values,
                    )
                )
            low, hi = arms

            def diff(f):
                return (f(hi) - f(low)) / n

            slopes = [diff(lambda a: a["at_two_pi"][t]["fraction"]) for t in range(4)]
            pred = -1 / (6 * k * k * (n * n - 4 * k * k))
            np.testing.assert_allclose(
                slopes, pred if locked else -1 / (3 * n * n), atol=2e-10, rtol=0
            )
            finite = [
                diff(lambda a: a["finite"][t]["fraction_per_g2"])
                for t in range(len(values))
            ]
            checks.append(
                dict(
                    k=k,
                    locked=locked,
                    j=j,
                    slopes=slopes,
                    finite_slopes=finite,
                    arms=arms,
                )
            )
            print(k, locked, j, slopes[0], finite, flush=True)
    return checks


if __name__ == "__main__":
    data = test()
    HERE.joinpath("passive.json").write_text(
        json.dumps(data, indent=2, allow_nan=False) + "\n"
    )
