"""Verify the comparison on independent contractions and both endpoint mirrors."""

from itertools import permutations
from math import factorial, pi, sin, sqrt

import numpy as np
from scipy.linalg import expm
from scipy.sparse import csr_matrix

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_polarization as u

c = u.c


def test_instrument_and_preparation():
    basis, spin = u.frame()
    np.testing.assert_allclose(basis.T@basis, np.eye(4), atol=1e-13)
    for x, y, z in (np.roll(spin, k, axis=0) for k in range(3)):
        np.testing.assert_allclose(x@x, np.eye(4), atol=1e-13)
        np.testing.assert_allclose(x@y, 1j*z, atol=1e-13)
    a = u.launch(spin)
    np.testing.assert_allclose(a.conj().T@a, np.eye(2)/2, atol=1e-13)
    np.testing.assert_allclose((a@a.conj().T).real, np.eye(4)/4, atol=1e-13)
    for s, p in zip(spin, u.PAULI, strict=True):
        np.testing.assert_allclose(s@a, a@p, atol=1e-13)
    g = (10+7*sqrt(2)-2*sqrt(5)+7*sqrt(10))/60
    amp = (9/11)*g/sqrt(60)
    assert sin(pi/50) < amp
    for op in c.t.currents(c.t.R)[:2]:
        np.testing.assert_allclose(op.T@op, amp**2*np.eye(4), atol=1e-14)
    # Plane of a successful column and its orthogonal refusal.
    t = sin(pi/50)
    v = np.array([t, sqrt(1-t*t)])
    for _ in range(12):
        v[0] *= -1
        direction = np.array([t, sqrt(1-t*t)])
        v = 2*direction*(direction@v)-v
    np.testing.assert_allclose(v, [1., 0.], atol=1e-13)


def test_reflections_restore_one_axis_in_both_controls():
    basis, spin = u.frame()
    names = {word: i for i, word in enumerate(c.w.WORDS)}
    for side, (p, q, d) in enumerate(((0, 8, 2), (8, 2, 0))):
        assert len(c.ports.fix((p, q, d))) == 1
        for extra in (False, True):
            r, = [m for m in c.ports.group() if m[p] == p and m[q] == (d if extra else q)
                  and (not extra or m[d] == q) and any(m != np.arange(12))]
            j = [names[c.ports.move(g, r)] for g in c.w.WORDS]
            a, b = c.ports.numerator()
            for matrix, expected in ((a, 7920), (b, 0)):
                assert np.trace(matrix[j]) == 0
                assert np.trace(matrix) == 2*expected
            proj = (np.eye(4)+basis.T@basis[j])/2
            np.testing.assert_allclose(proj@proj, proj, atol=1e-14)
            sing = np.linalg.svd((proj@spin@proj).reshape(3, -1), compute_uv=False)
            np.testing.assert_allclose(sing, [sqrt(2), 0., 0.], atol=1e-13)
            slots = np.arange(37)
            slots[12*side:12*(side+1)] = 12*side+r
            if extra:
                slots[33+side], slots[35+side] = 35+side, 33+side
            edges = c.EDGES+(u.EXTRA if extra else ())
            assert {frozenset(e) for e in edges} == {
                frozenset((slots[a], slots[b])) for a, b in edges}


def test_electric_and_work_prices_on_the_open_graph():
    # Test the oriented writes without a launch restriction.
    for i, j in c.EDGES+u.EXTRA:
        ends = c.LINKS+u.EXTRA
        x = np.zeros(8)
        if (i, j) in ends:
            x[ends.index((i, j))] = 3
        before = np.array([[4, i, 7, 9]])
        after = np.array([[4, j, 7, 9]])
        np.testing.assert_array_equal(
            c.shift(after, third=True)-c.shift(before, third=True), x[None, :])
    for owner, port, dest in [(c.t.R, 2, (1553752997, 1)), (c.p.T, 0, (1553752647, 3))]:
        assert c.ports.PEERS[owner, port] == dest
    b = u.book()
    assert len(b.words) == 792540
    assert np.isclose(b.energy.min(), -57/56) and b.energy.max() == 2.25
    assert np.max(np.sum(c.shift(b.words, third=True)**2, axis=1)) <= 171
    q, spin = u.frame()
    v = np.zeros((len(b.words), 2), complex)
    v[b.positions(0)] = (q@u.launch(spin))[:, None, :]/sqrt(12)
    w = b.kinetic@v+(b.energy[:, None]-(5-sqrt(10)/2))*v
    np.testing.assert_allclose(np.vdot(v, w), .5, atol=2e-13)
    expected = 729/1760-23*sqrt(10)/4400
    assert abs(np.linalg.norm(w)**2-.25-expected) < 1e-12


def test_projected_action_and_joint_probabilities():
    rng = np.random.default_rng(42)
    a = rng.normal(size=(12, 12))
    h = (a+a.T)/16
    x, y = np.linalg.qr(rng.normal(size=(12, 8)))[0].T.reshape(2, 4, 12)
    for t, m in zip((38, 64), u.transfer(csr_matrix(h), x.T, lambda z: y@z, (38, 64)),
                    strict=True):
        np.testing.assert_allclose(m, y@expm(-15j*t*h)@x.T, atol=1e-12, rtol=0)
    _, spin = u.frame()
    pair = m@u.launch(spin)
    pair /= np.linalg.norm(pair)
    for mark in (False, True):
        got = list(u.effects(pair, spin, mark))
        for i, axis in enumerate(u.AXES):
            x = np.einsum("i,ijk->jk", axis/np.linalg.norm(axis), u.PAULI)
            for j, t in enumerate(spin[1:]):
                joint = np.kron(x, t)
                if mark:
                    joint[:4, 4:] = joint[4:, :4] = 0
                v = pair.T.ravel()
                obs = np.vdot(v, joint@v)
                assert abs(obs-got[2*i+j]@[1, -1, -1, 1]) < 1e-13
    # Transmit a calibrated Bell pair unchanged with a fixed attenuation.
    for mark in (False, True):
        row = u.observe(rng, 1e-5*np.eye(4), spin, mark)
        assert np.sum(row["counts"]) == row["arrivals"] == u.ATTEMPTS-row["missed"]
        assert row["chsh"][0] <= row["predicted"] <= row["chsh"][1]
        assert row["rate"][0] <= 1e-10 <= row["rate"][1]
        # X,X and Z,Z agree. Y,Y has the opposite sign.
        a, b = u.AXES/np.linalg.norm(u.AXES, axis=1)[:, None]
        expected = a[2]-b[2] if mark else a[2]-b[2]-a[1]-b[1]
        assert abs(row["predicted"]-expected) < 1e-13


def test_four_channel_determinant():
    # Project onto the first four sharp columns in the integer chart.
    # Reduction at sqrt(10) = 162 modulo 1009. Do not normalize these columns.
    p = 1009
    b = u.book()
    h = b.kinetic
    h.data = (h.data*168).astype(np.int64)
    n = c.shift(b.words, third=True)//3
    bias = (n*(42*n+np.array([-69, -78, -12, -9, -99, -93, 0, 0]))).sum(axis=1)
    np.testing.assert_allclose(168*b.energy, bias, atol=1e-12, rtol=0)
    h.setdiag(h.diagonal()+bias)
    assert abs(h).sum(axis=1).max() < 5000
    a, d = c.ports.numerator()
    y = (162*a[:, :4]+d[:, :4]) % p
    x = np.zeros((len(b.words), 4), np.int64)
    x[b.positions(0)] = y[:, None, :]
    target = b.positions(1)
    poly = []
    for k in range(54):
        moment = (y.T@x[target].sum(axis=1)) % p
        poly.append((moment*pow(factorial(k), -1, p)) % p)
        x = (h@x) % p
    assert not np.any(poly[:45])
    # Entries below 45 vanish modulo p. An order exceeding 53 cannot
    # contribute to degree 188 with the other three orders at least 45.
    tail = np.array(poly[45:])
    coeff = 0
    for perm in permutations(range(4)):
        row = np.array([1], np.int64)
        for i, j in enumerate(perm):
            row = np.convolve(row, tail[:, i, j]) % p
        inv = sum(j > k for i, j in enumerate(perm) for k in perm[i+1:])
        coeff += (-1)**inv*row[8]
    assert coeff % p == 953
