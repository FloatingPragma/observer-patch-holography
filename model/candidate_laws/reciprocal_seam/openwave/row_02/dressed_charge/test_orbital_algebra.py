"""Exact detector identities on every copy of the dimension-four rotation irrep."""

import numpy as np
from sympy import Matrix, expand, sqrt, zeros

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import marker_turn as m


def character_gram(dest):
    """Tr(U_g† U_h) from permutation products, without an orbital eigenbasis."""
    index = {tuple(p): j for j, p in enumerate(dest)}
    assert len(index) == len(dest) == 60
    identity = index[tuple(range(12))]
    product = np.array([[index[tuple(p[q])] for q in dest] for p in dest])
    inverse = (product == identity).argmax(axis=1)
    elements = np.arange(60)
    assert np.all(product[inverse, elements] == identity)
    power = elements
    order = np.zeros(60, dtype=int)
    for n in range(1, 6):
        order[(power == identity) & (order == 0)] = n
        power = product[power, elements]
    assert np.bincount(order).tolist() == [0, 1, 15, 20, 0, 24]
    character = np.array([0, 4, 0, 1, 0, -1])[order]
    assert character@character == 60
    gram = character[product[inverse]]
    np.testing.assert_array_equal(gram@gram, 15*gram)
    return product, identity, gram


def fifth_turns(adj, dest):
    """Use exact chart coordinates to orient the two possible 72 degree steps."""
    slow, fast = m.frame_turns.identity.oriented_cell_frames()
    unit = np.eye(12, dtype=int)
    opposite = (unit+adj+adj@adj == 0).astype(int)
    pole = unit-opposite
    side = 2*adj+unit+opposite-1
    # The integer permutations preserve the two distance tables. At least
    # 45 of 60 have odd order, so the orientation character is trivial.
    assert np.all(adj[dest[:, :, None], dest[:, None, :]] == adj)
    for frame, sign in ((slow, 1), (fast, -1)):
        norm = frame[:, 0].dot(frame[:, 0])
        target = Matrix(pole) + sign*sqrt(5)*Matrix(side)/5
        assert (frame.T*frame-norm*target).applyfunc(expand) == zeros(12)
    turns = []
    for x in range(12):
        y = np.flatnonzero(adj[x])[0]
        choices = np.flatnonzero((dest[:, x] == x) & (adj[y, dest[:, y]] == 1))
        assert len(choices) == 2
        cross = slow[:, x].cross(slow[:, int(y)])
        positive = [g for g in choices if expand(cross.dot(slow[:, int(dest[g, y])])) > 0]
        assert len(positive) == 1
        turns.append(positive[0])
    return np.array(turns), pole, side


def coefficients(signs):
    """Coefficients of 5 times the detector, indexed by turn power and zeta power."""
    j = np.arange(5)
    roots = np.eye(5, dtype=int)[-np.outer(j, j) % 5]
    return np.einsum("jkp,k->jp", roots, signs)


def test_two_commuting_spin_algebras():
    adj, chart, _ = m.geometry()
    np.testing.assert_array_equal(chart[::2], chart[1::2])
    dest = chart[::2]
    product, identity, gram = character_gram(dest)
    turn, pole, side = fifth_turns(adj, dest)
    from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import orbital_balance as ob
    np.testing.assert_array_equal(ob.axes(), [ob.lift(dest[k]) for k in turn])
    powers = np.full((12, 5), identity, dtype=int)
    for j in range(1, 5):
        powers[:, j] = product[turn, powers[:, j-1]]
    assert np.all(product[turn, powers[:, -1]] == identity)
    # No zero Fourier mode. Vanishing against every group matrix implies zero
    # because the tested operator lies in their span and hence has zero norm.
    assert not gram[powers].sum(axis=1).any()
    pairs = product[powers[:, None, :, None], powers[None, :, None, :]]
    traces = gram[pairs]

    def multiply(left, right):
        weights = np.zeros((5, 5, 5), dtype=int)
        for k in range(5):
            for l in range(5):
                weights[:, :, (k+l) % 5] += np.outer(left[:, k], right[:, l])
        # Trace against every U_g. Reduce modulo 1 + z + z² + z³ + z⁴.
        out = np.einsum("xyijg,ijk->xykg", traces, weights)
        return out[:, :, :4]-out[:, :, 4:]

    slow = coefficients([0, 1, -1, 1, -1])
    fast = coefficients([0, 1, 1, -1, -1])
    for operator, sign in ((slow, 1), (fast, -1)):
        xy = multiply(operator, operator)
        # 50 times the dot product, with sqrt(5) = -1 - 2 z² - 2 z³.
        target = (50*pole[..., None]*np.array([1, 0, 0, 0])
                  + sign*10*side[..., None]*np.array([-1, 0, -2, -2]))
        np.testing.assert_array_equal(xy+xy.swapaxes(0, 1), target[..., None]*gram[identity])
    np.testing.assert_array_equal(multiply(slow, fast), multiply(fast, slow).swapaxes(0, 1))
