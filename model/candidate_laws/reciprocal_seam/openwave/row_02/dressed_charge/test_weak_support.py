"""Test the priced transfer minor, clocks, normalizable packet and Bell comparison."""

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_support as s


def test_block_hankel_and_full_word_diagonals():
    h, x, y = s.quotient()
    assert h.shape == (276096,)*2
    assert h.dtype == np.int64
    m = s.moments(h, x, y, 90)
    assert not m[:45].any()
    # The diagonals also come from the unreduced 628320-word calculation.
    assert m[45].tolist() == [[481, 109], [914, 682]]
    (a, b), (d, e) = m[45]
    assert (a*e-b*d) % s.PRIME == 382
    # Compute even the unused moments and eliminate all 92 rows directly.
    blocks = m[np.add.outer(np.arange(46), np.arange(46))]
    matrix = blocks.transpose(0, 2, 1, 3).reshape(92, 92)
    for i in range(len(matrix)):
        pivot = i+np.flatnonzero(matrix[i:, i])[0]
        matrix[[pivot, i]] = matrix[[i, pivot]]
        matrix[i] = matrix[i]*pow(int(matrix[i, i]), -1, s.PRIME) % s.PRIME
        matrix[i+1:] -= matrix[i+1:, i:i+1]*matrix[i]
        matrix[i+1:] %= s.PRIME
    assert np.array_equal(np.tril(matrix), np.eye(92))


def test_endpoint_law_and_price_for_each_transverse_direction():
    c = s.c
    g = c.p.g
    _, pairs, divergence, cycle, lift = g.graph()
    q = g.opening(False)+divergence*g.write(c.t.ROUTE)
    kick = g.write(c.PATH)
    r = lift*q[:-1, :]
    t = lift*(q+divergence*kick)[:-1, :]
    start = (r+t-kick)/2
    assert (r-t).dot(r+t) == 0
    assert cycle.rank() == len(pairs)-divergence.rank() == 3
    for u in cycle.columnspace():
        assert not any(divergence*u)
        for v in [u, -u]:
            first = start+v
            last = start+kick-v
            assert first.dot(first) == last.dot(last)
    cut = [28*(1 if i < j else -1)*start[pairs.index(tuple(sorted((i, j))))]
           for i, j in c.CUTS]
    assert np.array_equal(cut, s.FIELD)
    # Check the residual-dependent price using all physical words.
    w, _ = c.space()
    moves = c.shift(w)
    assert (moves*moves).sum(axis=1).max() == 153
    np.testing.assert_allclose(s.FIELD/28, c.preset(), atol=1e-14)
    assert s.errors()["probability"] < 3.87e-13


def test_symmetric_packet_cancellation():
    # Finite asymmetric source and analyser. Opposite offsets cancel the
    # linear change in the effect, even when the exchange does not commute.
    h = np.array([[.4, -.5], [-.5, .6]])
    v = np.diag([0., s.errors(.01)["price"]])
    x = np.array([1., 1j])/np.sqrt(2)
    y = np.array([2., 1.])/np.sqrt(5)
    before, nominal, after = [abs(y@expm(-2j*(h+k*v))@x)**2 for k in (-1, 0, 1)]
    allowance = s.errors(.01, 2)["probability"]
    assert abs((before+after)/2-nominal) < allowance < abs(after-nominal)


def test_witness_and_single_channel_control():
    # Replay the two-basis decoder at the calculated singular values. The
    # full propagation is available via --bell outside this fast check.
    diag = np.diag([.00028543396995166665, .00003087064272472279])
    h = np.array([[1., 1.], [1., -1.]])/np.sqrt(2)
    matrix = h@diag@np.diag([1., 1j])
    result = s.bell(matrix)
    # Recompute the bound from the actual successes. NumPy's large-bank
    # sampler differs across releases, even with the same seed.
    from scipy.stats import binomtest

    def minimum(branch):
        total = -1.
        for key in ("direct", "complementary"):
            miss, hit = result[branch][key]["counts"][-2:]
            total += binomtest(hit, hit+miss, alternative="greater").proportion_ci(
                confidence_level=1-.01/8192).low
        return total

    for branch in ("coherent", "copied"):
        assert abs(result[branch]["fidelity_lower"]-minimum(branch)) < 1e-10
    assert result["coherent"]["fidelity_lower"] > .5
    assert result["copied"]["fidelity_lower"] < .5
    assert result["packet_fidelity_lower"] > .60688
    for branch in ("coherent", "copied"):
        for basis in ("direct", "complementary"):
            assert sum(result[branch][basis]["counts"]) == 2**73
    agreement = np.trace(abs(h@diag@h)**2)/np.linalg.norm(diag)**2
    assert abs(result["fidelity"]-agreement) < 1e-13
    matrix[:, 1] = 0
    assert s.bell(matrix)["coherent"]["fidelity_lower"] < .5
