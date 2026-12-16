"""Two steady directions invisible under every charge-only visitor history."""

from flint import nmod_mat
import numpy as np

from ..row_23.neutral_balance import F, ID, WORDS
from .local_price import histories

# Ordered by the twenty three-upper words. Keep Gaussian integers until normalization.
X = np.array([-1, 1, 1, -1, 1, 1, -1, 3, 1, 1, -1, -1, -3, 1, -1, -1, 1, -1, -1, 1])
Y = np.array(
    [
        -2,
        2,
        1 + 1j,
        1 + 1j,
        1 + 1j,
        -2j,
        -1 - 1j,
        -2,
        -1 - 1j,
        1 + 1j,
        1 + 1j,
        -1 - 1j,
        -2,
        -1 - 1j,
        -2j,
        1 + 1j,
        1 + 1j,
        1 + 1j,
        2,
        -2,
    ]
)


def certificate():
    assert np.array_equal(F.conj().T @ F, ID)
    assert all(np.array_equal(F @ u, -1j * u) for u in (X, Y))
    assert np.vdot(X, Y) == 0 and np.vdot(X, X) == 36 and np.vdot(Y, Y) == 56
    assert [tuple(4 - x for x in w) for w in WORDS] == WORDS[::-1]
    assert np.array_equal(X[::-1], -X) and np.array_equal(Y[::-1], Y)
    # Monic characteristic polynomial reduced via i -> 256 mod 65537.
    scaled = 32 * F
    real, imag = scaled.real.astype(int), scaled.imag.astype(int)
    assert np.array_equal(real + 1j * imag, scaled)
    poly = nmod_mat((real + 256 * imag).tolist(), 65537).charpoly()
    repeat = poly.gcd(poly.derivative())
    assert repeat.degree() == 1 and int(repeat[0]) == 8192 and int(repeat[1]) == 1
    cross = X @ histories(2, (0, 2)) @ Y
    assert np.array_equal(cross, [8 - 1j, 1j, -1j, -8 + 1j])
    return cross


def arms():
    return np.column_stack(
        [(X / 6 + sign * 1j * Y / np.sqrt(56)) / np.sqrt(2) for sign in (1, -1)]
    )


if __name__ == "__main__":
    print(certificate())
