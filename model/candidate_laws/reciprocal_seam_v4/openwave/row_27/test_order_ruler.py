"""Early/late colour comparisons on the two real contacts of A."""

from itertools import product

import numpy as np
from flint import arb, ctx

from . import interval_ruler as r
from ..row_26.one_visit import bases


def test_active_signs_and_precision():
    # Each choice is the age of 1, then the common age of 3 and 4.
    with ctx.workprec(160):
        tables = [r.matrix(r.B + cut) for cut in ((), (1,), (3,), (1, 3))]
        for j, sign in [(3, 1), (4, -1)]:
            for m, a in product(tables[1:3], (tables[0], tables[3])):
                gap = sign * (m[1, j] - a[1, j])
                assert arb(".0518019") < gap < arb(".051802")
                assert gap > 4 * arb(".01295")
        for m in tables:
            assert arb(".6396274") < m[0, 5] < arb(".6396275")


def test_actual_early_and_late_records():
    # Four interior sites in order 1,2,3,4. Measure 1 at one stop, 3 and 4 at
    # the other selected stop, keeping the partner letter even when ignored.
    rho = r.s.full_reference("A")
    eye = np.eye(9)
    swap = eye.reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
    turn = (eye + 1j * swap) / (1 + 1j)
    both = np.kron(turn, turn)
    effects = np.zeros((2, 2, 2, 81, 81), complex)
    for basis in bases():
        ps = [np.outer(v, v.conj()) for v in basis.T]
        for a, b in product(range(3), repeat=2):
            # Third and fourth letters a,b, with the first matching one of them.
            right = np.kron(ps[a], ps[b])
            for j, c in enumerate((a, b)):
                left = np.kron(ps[c], np.eye(3))
                for u, v in product(range(2), repeat=2):
                    early = np.kron(eye if u else left, eye if v else right)
                    late = np.kron(left if u else eye, right if v else eye)
                    branch = late @ both @ early
                    effects[u, v, j] += branch.conj().T @ branch / 4
    # Exact structural control. The sum of both match effects is unchanged
    # when the time of the right report moves, for EVERY four-site input.
    np.testing.assert_allclose(
        effects[:, 0].sum(axis=1), effects[:, 1].sum(axis=1), atol=2e-15, rtol=0
    )
    for u, v in product(range(2), repeat=2):
        m = r.matrix(r.B + (1,) * u + (3,) * v)
        p = 1 - 2 * np.trace(effects[u, v] @ rho, axis1=1, axis2=2)
        np.testing.assert_allclose(
            p, [float(m[1, j]) for j in (3, 4)], atol=3e-10, rtol=0
        )
        # Retain the complete two-colour marginal in a check of the source
        # rotations. The discarded rotation label is not a detector input.
        action = np.kron(turn if u else eye, turn if v else eye)
        full = (action @ rho @ action.conj().T).reshape((3,) * 8)
        for j in (2, 3):
            perm = [0, j, 1, 5 - j]
            pair = np.transpose(full, perm + [w + 4 for w in perm]).reshape(9, 9, 9, 9)
            observed = np.trace(pair, axis1=1, axis2=3)
            odd = float(m[1, j + 1])
            expected = odd * (eye - swap) / 6 + (1 - odd) * (eye + swap) / 12
            np.testing.assert_allclose(observed, expected, atol=3e-10, rtol=0)


def test_orientation_control():
    # Parallel stationary observers in flat units, with spatial gap 5 and
    # elapsed proper time 3. Reversing just one local order reverses the sign.
    r = np.sqrt(25 - (np.arange(2)[:, None] * 3 - np.arange(2) * 3) ** 2)

    def difference(h):
        return h[0, 0] + h[1, 1] - h[1, 0] - h[0, 1]

    assert difference(r) == 2
    assert difference(r[:, ::-1]) == -2
