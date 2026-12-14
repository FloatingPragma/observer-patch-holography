"""Exact local uniqueness of the homogeneous stress equations, both visit orders."""

import numpy as np

PRIME = 101
IMAG = 10


def basis(vectors):
    """Rows generating their span mod 101. The inputs are int64 residues."""
    mat = vectors.copy() % PRIME
    n = 0
    for j in range(mat.shape[1]):
        rows = np.flatnonzero(mat[n:, j])
        if rows.size:
            k = n + rows[0]
            mat[[n, k]] = mat[[k, n]]
            mat[n] = mat[n] * pow(int(mat[n, j]), -1, PRIME) % PRIME
            mat[n + 1 :] = (mat[n + 1 :] - mat[n + 1 :, j, None] * mat[n]) % PRIME
            n += 1
    return mat[:n]


def blocks(phase, adjoint=False, booked=False):
    """G over ten visits, omit its overall scalar. Conjugate before reduction."""
    order = ((0, 2), (1, 3))
    layer = [order[(phase + t) % 2] for t in range(10)]
    out = np.eye(243, dtype=np.int64)
    for pair in reversed(layer) if adjoint else layer:
        for i in pair:
            flipped = (
                out.reshape((3,) * 5 + (-1,)).swapaxes(i, i + 1).reshape(out.shape)
            )
            # T=(I+iS)/(1+i), common denominator can be omitted.
            out = (
                flipped
                if booked
                else (out + (-1 if adjoint else 1) * IMAG * flipped) % PRIME
            )
    return out.reshape(81, 3, 81, 3).transpose(1, 3, 0, 2).reshape(9, 81, 81)


def test_ten_visits_no_surviving_local_operator():
    assert (1 + IMAG**2) % PRIME == 0
    for phase in (0, 1):
        forward, back = blocks(phase), blocks(phase, True)
        # Output colour 1 or 2, different from input at last holder.
        excluded = forward[[3, 5, 6, 7]].reshape(-1, 81)
        assert not excluded[:, 0].any()
        assert len(basis(excluded)) == 80
        # All images of the all-0 vector under alternating G and G* blocks.
        sp = np.eye(81, dtype=np.int64)[:1]
        for bank, rank in zip(
            (forward, back, forward, back, forward), (3, 8, 29, 77, 81), strict=True
        ):
            sp = basis((bank @ sp.T).transpose(0, 2, 1).reshape(-1, 81))
            assert len(sp) == rank
        # In contrast a marker following whole exchanges really makes the circuit.
        assert np.array_equal(blocks(phase, booked=True)[0], np.eye(81))


def test_local_bijection_and_reflection():
    # r,l are twice the two directed parts. Stock travels at each visit
    # in the booked control. At an unserved end its direction reverses.
    for phase in (0, 1):
        w = np.eye(5, dtype=int)
        for t in range(10):
            layer = (phase + t) % 2
            sign = np.where(np.arange(5) % 2 == layer, 1, -1)[:, None]
            m = w * sign
            r, left = w + m, w - m
            j = np.vstack((np.zeros(5), r[:-1] - left[1:], np.zeros(5))) / 2
            k = np.vstack((left[0], (r[:-1] + left[1:]) / 2, r[-1]))
            after = w.copy()
            for a in range(layer, 4, 2):
                after[[a, a + 1]] = w[[a + 1, a]]
            momentum = -after * sign
            assert np.array_equal(w - after, np.diff(j, axis=0))
            assert np.array_equal(m - momentum, np.diff(k, axis=0))
            assert np.array_equal(m + momentum, j[:-1] + j[1:])
            assert np.array_equal(w + after, k[:-1] + k[1:])
            w = after
        assert np.array_equal(w, np.eye(5))
