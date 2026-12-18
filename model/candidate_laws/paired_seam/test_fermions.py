"""Independent check in the occupation basis. No pair reduction or phase input."""

import numpy as np
import pytest
from scipy.sparse import csr_matrix, diags, eye, kron
from scipy.sparse.linalg import expm_multiply

from .experiment import hands
from .sector import Law, Pair


def lower(index, modes):
    sign = diags([1.0, -1.0], format="csr")
    annihilate = csr_matrix([[0.0, 1.0], [0.0, 0.0]])
    result = eye(1)
    for i in range(modes):
        factor = sign if i < index else annihilate if i == index else eye(2)
        result = kron(result, factor, format="csr")
    return result


def two_sites(same_sign=False, hop=1.0, offset=0.0):
    """One colour mode, two weak modes and their duals per site, arbitrary weak frame.

    This restriction is invariant before the clock rotation. It checks fermion
    exchange and all occupations of these modes, including the filled bands.
    """
    modes = 12
    size = 1 << modes
    a = [[lower(6 * x + 2 * i, modes) for i in range(3)] for x in range(2)]
    b = [[lower(6 * x + 2 * i + 1, modes) for i in range(3)] for x in range(2)]
    h = csr_matrix((size, size), dtype=complex)
    balance = []
    pair = []
    for x in range(2):
        charge = 0
        count = 0
        terms = []
        for i in range(3):
            c, d = a[x][i], b[x][i]
            na, nb = c.T @ c, d.T @ d
            h += ((4 if i == 0 else 6) + offset) * (na + nb)
            count += na - nb
            charge += (2 if i == 0 else -3) * (na - nb)
            terms.append(c.T @ d.T)
        balance.append(count)
        pair.append(terms)
        h += count @ count / 2
        if x == 0:
            # One electric edge. On neutral states its value is fixed by the left home.
            field = (charge.diagonal() + 6) % 13 - 6
            h += diags(field**2 / 2)

    frame = np.array([[1, 0, 0], [0, 1, 1j], [0, 1j, 1]], complex)
    frame[1:] /= np.sqrt(2)
    for i, j in zip(*np.nonzero(frame), strict=True):
        step = -frame[i, j] * (a[1][i].T @ a[0][j])
        step += (-1 if same_sign else 1) * frame[i, j].conj() * (b[1][i].T @ b[0][j])
        h += hop * (step + step.getH())
    return h, pair, balance


@pytest.fixture(scope="module")
def bond():
    return two_sites()


def test_pair_creation_commutators_and_the_same_sign_failure(bond):
    for (h, pair, _), same in [(bond, False), (two_sites(True), True)]:
        for indices, cost in [([0], 8), ([1, 2], 12)]:
            eta = sum(terms[i] for terms in pair for i in indices)
            error = h @ eta - eta @ h - cost * eta
            residual = np.max(abs(error.data), initial=0)
            if same:
                assert residual > 1
            else:
                assert residual < 1e-12


@pytest.mark.parametrize("s", [0.12, 0.39, 0.67])
def test_read_clock_and_split_directly_in_4096_dimensions(bond, s):
    h, pair, balance = bond
    wc = [sum(terms[1:]) for terms in pair]
    cc = [terms[0] for terms in pair]
    eta = sum(wc) + sum(cc)
    vacuum = np.zeros(h.shape[0])
    vacuum[0] = 1
    # Superpose the two on-site singlets before rotating each mode through pi/4.
    source = (wc[0] - wc[1]) @ vacuum / 2
    prepared = expm_multiply(np.pi / 4 * (eta - eta.T), source)
    final = expm_multiply(-1j * s * h, prepared)
    p = Pair(Law(), "weak", 2, closed=False)
    initial = (p.ket(0, 0) - p.ket(1, 1)) / np.sqrt(2)
    joint = p.endpoints(p.release(initial, s))
    assert np.isclose(np.vdot(final, final), 1)
    assert np.linalg.norm((balance[0] + balance[1]) @ final) < 1e-12
    for home in range(2):
        split = np.linalg.norm(balance[home] @ final) ** 2
        assert abs(split - joint[0, 1] - joint[1, 0]) < 1e-12
        z = np.vdot(final, wc[home] @ (cc[home].T @ final)) / 2
        # The two-mode restriction has visibility 1/2. Full weak spin has 3/4.
        x, y = hands("weak", joint, home, s)
        assert abs(z * 1.5 - complex(x - 0.5, y - 0.5)) < 1e-12
