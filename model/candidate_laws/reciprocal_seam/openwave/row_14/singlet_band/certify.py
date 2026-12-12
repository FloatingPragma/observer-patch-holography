"""A rational residual on the infinite winding space, including both cut edges."""

from . import measure as M
import numpy as np

DEN = 10**12


def phase(m):
    """Round a tenth root to rationals, then verify its real and imaginary parts."""
    c, s = round(DEN * np.cos(m * M.PITCH)), round(DEN * np.sin(m * M.PITCH))
    if m in (0, 5):
        assert abs(c) == DEN and s == 0 and (c > 0) == (m == 0)
    else:
        assert (c > 0) == (m <= 2) and s > DEN // 2
        # 4 |cos| = sqrt(5) +/- 1.
        b = 4 * abs(c) - (DEN if m in (1, 4) else -DEN)
        assert (b - 4) ** 2 < 5 * DEN**2 < (b + 4) ** 2
        assert abs(c * c + s * s - DEN**2) < 2 * DEN
    return c, s


def proof(data, level, m):
    state, e, _ = level
    B = M.opened()[6][:90, :5].toarray()
    G = B.T @ B
    transform = np.linalg.pinv(B) @ M.opened()[5][:90, :5].toarray()
    z = state.reshape(-1, 5) @ transform.T
    x = np.rint(10**13 * np.column_stack((z.real.ravel(), z.imag.ravel()))).astype(
        np.int64
    )
    A, T = data[8:]
    assert int(np.max(abs(x))) < 10**13
    assert max(int(np.max(abs(P).sum(axis=1))) for P in (A, T)) < 100000
    # No unrepresented image. A single swap changes the total raw flux by <=4.
    assert not np.any(x.reshape(-1, 5, 2)[abs(data[1].sum(axis=1)) > 46])
    assert A.dtype == T.dtype == np.int64
    h = (A @ x).astype(object)
    t = (T @ x).astype(object)
    scale = round(e * DEN)
    c, s = phase(m)
    x = x.astype(object)

    def dot(a, b):
        return sum(
            (
                a.reshape(-1, 5, 2).transpose(0, 2, 1).reshape(-1, 5)
                @ G
                * b.reshape(-1, 5, 2).transpose(0, 2, 1).reshape(-1, 5)
            ).ravel()
        )

    norm = dot(x, x)
    residual = h * DEN - x * (scale * 18)
    trans = t * DEN - x @ np.array([[c, -s], [s, c]], dtype=object)
    assert norm > 0
    # Relative norms of both defects < 10^-8. The irrational root
    # approximation contributes less than 10^-11 separately.
    assert dot(residual, residual) * 10**16 < norm * (18 * DEN) ** 2
    assert dot(trans, trans) * 10**16 < norm * DEN**2
    assert abs(dot(x, residual)) * 10**11 < 18 * DEN * norm
    return scale
