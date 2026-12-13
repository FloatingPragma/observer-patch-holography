"""Exact current on both angular doublets and their three degenerate quartets."""

from itertools import combinations

import numpy as np
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import (
    orbital_current as c, weak_angular as a,
)
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.test_orbital_algebra import (
    fifth_turns,
)
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.test_orbital_current import (
    multiply,
)


PAIRS = a.w.PAIRS
UNIT = np.eye(66, dtype=np.int64)
INCIDENCE = np.array([[int(i in ij) for ij in PAIRS] for i in range(12)], dtype=np.int64)


def contractions():
    """Compute all pair matrix elements at port zero using the orbits fixing it."""
    words = a.inventory()
    # Coefficient of each unordered pair in (a, 9b-5a, u, r, s) by its two labels.
    weights = np.zeros((4, 4, 5), dtype=np.int64)
    weights[1, 2] = weights[2, 1] = (-1, 5, 1, 0, 0)
    weights[2, 2] = (2, -10, 1, 0, 0)
    weights[1, 3] = weights[3, 1] = (0, 18, 0, 1, 0)
    weights[2, 3] = weights[3, 2] = (0, -9, 0, 1, 0)
    weights[3, 3] = (0, 0, 0, 0, 1)
    # Nine possible label pairs, excluding U,U. Each label supplies a zero
    # relation by summing the zero pair rows at ports carrying that label.
    # The five displayed columns span the quotient by those four relations.
    patterns = [(i, j) for i in range(4) for j in range(i, 4) if (i, j) != (1, 1)]
    basis = [[pair.count(k) for k in range(4)]+weights[pair].tolist() for pair in patterns]
    assert sp.Matrix(basis).det() != 0

    def column(pair):
        i, j = pair
        return weights[words[:, i], words[:, j]]

    # The two memberships of zero and the intersection size classify the
    # matrix entries under every relabelling of the other eleven ports.
    masks = [np.isin(words[:, 0], [2, 3]), words[:, 0] == 2]
    data = np.empty((3, 5, 5, 66, 66), dtype=np.int64)
    blocks = {}
    for i, left in enumerate(PAIRS):
        for j, right in enumerate(PAIRS):
            key = (0 in left, 0 in right, len(set(left) & set(right)))
            if key not in blocks:
                x, y = column(left), column(right)
                blocks[key] = [x.T@y, *(x[m].T@y[m] for m in masks)]
            data[:, :, :, i, j] = blocks[key]
    return data


def test_all_negative_labels_and_copy_mixing():
    # Q = 110 times the projector onto unordered pairs with zero row sums.
    q = 110*UNIT-11*INCIDENCE.T@INCIDENCE+2
    assert np.array_equal(q@q, 110*q) and not (INCIDENCE@q).any()
    assert np.trace(q) == 54*110
    gram, charge, lower = contractions()
    # G and B below carry a common factor 3. Each pair word has 126 fillings.
    g = np.array([[198, 0, 0, 0, 0], [0, 39600, 0, 0, 0],
                  [0, 0, 72, -80, 20], [0, 0, -80, 260, -120], [0, 0, 20, -120, 140]])
    b = np.array([[57, 300, 36, -40, 10], [300, -10500, 0, -700, 400],
                  [36, 0, 6, -30, 15], [-40, -700, -30, 50, -50], [10, 400, 15, -50, 25]])
    # T intertwines every permutation. Thus the same equation holds for each
    # n_i. The scalar term drops out of [n_i,S_ij], leaving B times the
    # pair commutator even between different copies.
    unit, flag = q@q, (q*INCIDENCE[0])@q
    np.testing.assert_array_equal(q@gram@q, 42*g[..., None, None]*unit)
    for count, current, readings in [
        (7, b, charge),
        (2, np.array([[162, 0], [0, 0]]), lower[:2, :2]),
    ]:
        n = len(current)
        scalar = count*g[:n, :n]-2*current
        expected = scalar[..., None, None]*unit+12*current[..., None, None]*flag
        np.testing.assert_array_equal(12*(q@readings@q), 42*expected)

    gram, coupling = sp.Matrix(g), sp.Matrix(b)
    assert gram.is_positive_definite
    normal = gram.cholesky().inv()
    response = normal*coupling*normal.T
    assert response[:2, :2] == sp.Matrix([[38, 10*sp.sqrt(2)], [10*sp.sqrt(2), -35]])/132
    assert (88*response[:2, :2]).eigenvals() == {1+s*sp.sqrt(681): 1 for s in (-1, 1)}
    assert (44*response).eigenvals() == {x: 1 for x in (-26, -11, -5, 10, 25)}


def move(p):
    """Positive turn on kets, with the input pair indexing a column."""
    rows = [PAIRS.index(tuple(sorted((p[i], p[j])))) for i, j in PAIRS]
    return UNIT[rows].T


def signs(turns, bins):
    # F = 5 O/(i sin(72 degrees)) in the basis (1, sqrt(5)).
    trig = np.array([(0, 0), (2, 0), (-1, 1), (1, -1), (-2, 0)])
    out = np.zeros((2, 12, 66, 66), dtype=np.int64)
    for x, p in enumerate(turns):
        v = np.arange(12)
        for t in range(5):
            factor = sum(trig[(k*t) % 5] for k in bins)
            out[:, x] -= factor[:, None, None]*move(v)
            v = v[p]
    return out


def volumes(frame, r):
    # Exact 5 v_z.(v_i cross v_j)/sin(72 degrees), including both orientations.
    norm = frame[:, 0].dot(frame[:, 0])
    scale = 3-sp.sqrt(5) if r == 1 else 1+sp.sqrt(5)
    assert sp.expand(scale**2*norm**3*(5+sp.sqrt(5))/8) == 25
    out = np.zeros((2, 12, 12, 12), dtype=np.int64)
    for i, j in combinations(range(12), 2):
        v = frame.T*frame[:, i].cross(frame[:, j])
        for z, det in enumerate(v):
            value = sp.expand(scale*det)
            b = int(value.coeff(sp.sqrt(5)))
            u = int(sp.expand(value-b*sp.sqrt(5)))
            assert value == u+b*sp.sqrt(5)
            out[:, z, i, j] = u, b
            out[:, z, j, i] = -u, -b
    return out


def products(left, right):
    """All ordered products of the twelve operators over Q(sqrt(5))."""
    x, y = left[:, :, None], right[:, None, :]
    return np.array([x[0]@y[0]+5*(x[1]@y[1]), x[0]@y[1]+x[1]@y[0]])


def test_current_and_oriented_pauli_products_at_every_axis():
    adj, chart, _ = c.ob.marker.geometry()
    turns, pole, side = fifth_turns(adj, chart[::2])
    h, p, _ = a.w.chamber()
    # C = 600 P_min in the basis 1, sqrt(2), sqrt(5), sqrt(10).
    big = np.array([10*p, 0*p, 0*p, (10*UNIT-h)@p], dtype=np.int64)
    np.testing.assert_array_equal(multiply(big, big), 600*big)
    assert np.trace(big[0]) == 2400 and np.trace(big[3]) == 0
    currents = []
    for i, j in c.EDGES:
        perm = np.arange(12)
        perm[i], perm[j] = j, i
        mask = INCIDENCE[i]
        currents.append((mask[:, None]-mask)*move(perm))

    frames = c.ob.marker.frame_turns.identity.oriented_cell_frames()
    i, j = zip(*c.EDGES)
    both = []
    for r, frame, bins, table in zip((1, -1), frames, ((1, 3), (1, 2)), c.frames(), strict=True):
        weights = volumes(frame, r)
        a0, a5 = weights[:, :, i, j]
        np.testing.assert_allclose((a0+np.sqrt(5)*a5)*np.sin(2*np.pi/5)/5, table,
                                   atol=1e-14, rtol=0)
        f = signs(chart[::2][turns], bins)
        for axis in range(12):
            # J = 10 sum_e w_e J_e/(i sin(72 degrees)). The edge commutator
            # carries 1/2. With gain g, C J C = 1200 g F C.
            current = np.zeros_like(big)
            current[[0, 2]] = np.einsum("ke,eij->kij", weights[:, axis, i, j], currents)
            sign = np.zeros_like(big)
            sign[[0, 2]] = f[:, axis]
            gain60 = np.array([10, 7*r, -2*r, 7])
            actual = multiply(big, multiply(current, big))
            target = 20*multiply(gain60, multiply(sign, big))
            np.testing.assert_array_equal(actual, target)

        # Check O_i O_j = dot(i,j) I + i sum_z volume(z,i,j) O_z/4 on the
        # whole type-four pair space. F acts there before either line is chosen.
        fp = f@p
        dot = np.array([-200*pole+40*r*side, 40*pole-40*r*side])
        target = dot[..., None, None]*p
        for u, v in np.ndindex(2, 2):
            target[u ^ v] += (5 if u == v == 1 else 1)*np.einsum(
                "zij,zkl->ijkl", weights[u], fp[v])
        np.testing.assert_array_equal(4*products(f, fp), target)
        both.append(f)
    slow, fast = both
    np.testing.assert_array_equal(products(slow, fast@p), products(fast, slow@p).swapaxes(1, 2))
