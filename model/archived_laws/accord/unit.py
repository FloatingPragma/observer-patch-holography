"""Unit clock comparison. Exact restriction to one excitation, no surviving-path filter."""

import json
from math import pi, sqrt
import numpy as np
from scipy import sparse as sp

if __package__:
    from .encounter import star, swap, sign, HERE
    from .passive import series, phase, reading
else:
    from encounter import star, swap, sign, HERE
    from passive import series, phase, reading


def comparison(size):
    n = 5 + size
    # Isometry from the fixed-charge register to all 2**size bit assignments.
    active = np.array([2**size - 1 - 2**i for i in reversed(range(size))])
    emb = sp.kron(sp.eye(32), sp.eye(2**size, format="csr")[:, active], format="csr")
    H = sum(sp.eye(2**n) - swap(n, 5, 5 + j) for j in range(1, size))
    H += sum(sp.eye(2**n) - swap(n, 0, j) for j in range(1, 5))
    free = emb.T @ H @ emb
    assert sp.linalg.norm(H @ emb - emb @ free) < 1e-12
    V = emb.T @ (sp.eye(2**n) - swap(n, 0, 5)) @ emb
    Z = emb.T @ sign(n, 5) @ emb
    a = np.ones(size) / sqrt(size)
    b = a.copy()
    b[0] *= 1 - size
    b /= sqrt(size - 1)
    # Read both central quadratures without using the source.
    bright = np.outer(a, a) + np.outer(b, b)
    dark = sp.kron(sp.eye(32), np.eye(size) - bright)
    assert max(sp.linalg.norm(dark @ op - op @ dark) for op in (free, V, Z)) < 1e-12

    def lift(x):
        return sp.kron(sp.eye(32), x)

    Bx = lift(np.outer(a, b) + np.outer(b, a))
    By = lift(1j * (np.outer(a, b) - np.outer(b, a)))
    # H b=size*b while H a=0. Under free evolution <Bx>+i<By> rotates forward.
    return (free, V, Bx, By, dark), a, b


def main():
    rows = []
    for size in (2, 4):
        op, a, b = comparison(size)
        for j in (1, 2):
            n = 2 * j + 1
            arms = []
            for high in (False, True):
                st, E, _ = star(4, j, not high)
                q = []
                for phi in (0.0, 0.83):
                    psi = np.kron(st, ((a + np.exp(1j * phi) * b) / sqrt(2))[:, None])
                    z = series(op, psi, 2 * pi)
                    assert np.max(abs(z[2])) < 1e-10
                    np.testing.assert_allclose(
                        z[:2, 0], [np.cos(phi), -np.sin(phi)], atol=1e-11
                    )
                    q.append(phase(z, size / 2, 2 * pi))
                    if phi == 0.0:
                        finite = []
                        for g in (1.0, 0.125, 0.03125):
                            x, y, loss = reading(op, psi, 2 * pi, g)
                            assert abs(loss) < 1e-11
                            finite.append(
                                float(np.arctan2(y, x) / (size * 2 * pi * g * g))
                            )
                arms.append(dict(energy=4 - E, q=q, finite=finite))
            coef = 4 * (size - 1) / size**2
            expected = -coef / (6 * (size / 2) ** 2 * (n * n - size * size))
            slope = (np.array(arms[1]["q"]) - arms[0]["q"]) / n
            actual = (np.array(arms[1]["finite"]) - arms[0]["finite"]) / n
            print(size, j, expected, slope, actual, flush=True)
            np.testing.assert_allclose(slope, expected, rtol=0, atol=2e-10)
            rows.append(
                dict(
                    hands=size,
                    j=j,
                    arms=arms,
                    expected=expected,
                    slope=slope.tolist(),
                    finite=actual.tolist(),
                )
            )
    return dict(phase=[0.0, 0.83], g=[1.0, 0.125, 0.03125], rows=rows)


if __name__ == "__main__":
    HERE.joinpath("unit.json").write_text(
        json.dumps(main(), indent=2, allow_nan=False) + "\n"
    )
