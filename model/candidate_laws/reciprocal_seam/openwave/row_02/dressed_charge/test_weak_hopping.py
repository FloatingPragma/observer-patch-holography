"""Direct labelled words, local rotation intertwiners and a counts-only replay."""

from itertools import permutations
from math import sqrt

import numpy as np
from scipy.linalg import expm
import sympy as sp

from . import weak_hopping as w

c = w.c


def test_physical_gates_and_price_degeneracy_on_labelled_words():
    assert w.swap_term(5, 0).flux == w.swap_term(6, 0).flux == 3
    assert w.swap_term(0, 5).flux == w.swap_term(0, 6).flux == -3
    assert w.source()["work"]["11"] == "1/9"
    # Colour permutations explicitly, with a second distinguishable position
    # symmetrized for two physical D's. No signed chamber action in these swaps.
    loc = np.array(list(permutations(range(12), 5)))
    rgb = loc[:, :3]
    sign = np.sign((rgb[:, 1]-rgb[:, 0])*(rgb[:, 2]-rgb[:, 0])*(rgb[:, 2]-rgb[:, 1]))
    ids = {tuple(t): i for i, t in enumerate(c.TRIPLES)}
    triples = np.array([ids[tuple(t)] for t in np.sort(rgb, axis=1)])

    def value(p):
        j = p-(rgb < p[:, None]).sum(axis=1)
        return c.line_basis(1)[9*triples+j]*sign[:, None]/sqrt(6)

    a, d = value(loc[:, 3]), value(loc[:, 4])
    charged, other = a/sqrt(8), (a+d)/sqrt(14)
    both = np.hstack((charged, other))
    for vectors in (charged, other):
        np.testing.assert_allclose(vectors.T@vectors, np.eye(4), atol=2e-13)
    powers = 12**np.arange(5)
    address = np.full(12**5, -1)
    address[loc@powers] = np.arange(len(loc))
    total = np.zeros_like(both)
    for i, j in c.angular.CELL_SEAMS:
        p = np.arange(12)
        p[i], p[j] = j, i
        total += (both-both[address[p[loc]@powers]])/2
    np.testing.assert_allclose(total, both*c.detector()[0][1], atol=2e-14)
    # Condition on an actual empty mouth of the neutral chamber. Remove the
    # marked stock from the emitting word, or fill that hole at the receiver.
    ground = w.blank()[triples]*sign[:, None]/sqrt(54)
    for port in (w.A, w.B):
        l = loc[:, 3] == port
        d0 = loc[:, 4] == port
        actual = charged[l].T@ground[l]
        np.testing.assert_allclose(actual, w.insertion(port), atol=1e-14)
        np.testing.assert_allclose(charged[d0].T@ground[d0], -actual/8, atol=1e-14)
        np.testing.assert_allclose(sqrt(2)*other[l].T@ground[l], sqrt(7/8)*actual, atol=1e-14)


def test_port_stabilizers_fix_exactly_one_local_map():
    adj = c.angular.w.ob.marker.geometry()[0]
    group = c.angular.actions()[0]
    opposite = c.angular.w.ob.chamber()[2]
    all_turns = [x for p in group for x in (p, opposite[p])]
    line = c.line_basis(1)
    for port in (0, w.A, w.B):
        keep = [p for p in all_turns if p[port] == port]
        assert len(keep) == 10
        m = w.insertion(port)
        rows = []
        for p in keep:
            np.testing.assert_array_equal(adj[p][:, p], adj)
            small = w.reflection(p)
            signed = c.matrix(c.action(p))
            big = line.T@(signed@line)
            np.testing.assert_allclose(signed@line, line@big, atol=1e-13)
            np.testing.assert_allclose(big@m, m@small, atol=1e-14)
            rows.append(np.kron(big, np.eye(3))-np.kron(np.eye(4), small.T))
        assert np.linalg.matrix_rank(np.vstack(rows), tol=1e-10) == 11
        if port == w.A:
            assert set(w.REFLECTIONS) <= {tuple(x) for x in keep}
    assert w.overlap() == (sp.Rational(4, 5), sp.Rational(16, 25))
    def p(i):
        return np.linalg.svd(w.insertion(i))[0][:, :2]

    values = np.linalg.svd(p(w.A).T@p(0), compute_uv=False)
    np.testing.assert_allclose(values, [sqrt(.8), 0], atol=1e-14)
    # On a matched aperture the second singular value survives.
    np.testing.assert_allclose(p(0).T@p(0), np.eye(2), atol=1e-14)


def test_signed_reference_and_reversal():
    available, m, _ = w.rail.channel()
    a, p, beta, h, _, _, _, y, rho = w.theory()
    assert a == available and abs(p-np.linalg.norm(m)**2/2) < 1e-15
    transfer = np.kron(w.insertion(w.A).T, w.insertion(w.B))
    modes = np.linalg.svd(transfer, compute_uv=False)
    np.testing.assert_allclose(modes, np.r_[[beta]*4, np.zeros(8)], atol=1e-14)
    assert np.linalg.matrix_rank(y) == 2
    score = 2*sqrt(np.linalg.det(y.T@y))/np.sum(y*y)
    assert .9584 < score < .9585
    input_columns = np.kron(m, np.eye(3))/sqrt(6)
    moved = transfer@input_columns
    assert abs(np.sum(moved*moved)/p-h) < 1e-15
    assert abs(np.linalg.norm(transfer.T@moved)**2/(p*h)-beta**2) < 1e-15
    # Trace the outgoing neutral coordinates. Receiver spin is independent of R.
    amp = moved.reshape(3, 4, 2, 3)/sqrt(p*h)
    br = np.einsum("abri,acsi->brcs", amp, amp).reshape(8, 8)
    np.testing.assert_allclose(br, np.kron(rho, y.T@y/np.sum(y*y)), atol=1e-14)
    z, x = w.rail.spin()
    np.testing.assert_allclose(z@rho, -rho, atol=1e-13)
    assert abs(np.trace(x@rho)) < 1e-13


def test_direct_phase_and_counts():
    rng = np.random.default_rng(w.SEED)
    _, _, beta, h, lower, _, arrived, _, _ = w.theory()
    for gain, mark in ((1., False), (.5, False), (1., True)):
        row = w.bank(rng, gain, mark)
        result = w.replay(row)
        assert sum(row["bridge"]) == sum(row["reversal"]) == w.TRIALS
        assert np.asarray(row["spin"]).sum() == row["bridge"][2]
        assert all(sum(x) == w.TRIALS for x in row["phase"])
        for key, target in [("direct", sqrt(h)), ("double_ratio", 7/512),
                            ("reverse", beta), ("gain", gain), ("amplitude", 0 if mark else sqrt(h))]:
            assert result[key][0] < target < result[key][1]
        assert result["near"][1] < 1.30 if mark else result["near"][0] > 2.69
        assert max(map(abs, result["far"])) < .01
        # Coefficients in the nonorthogonal list A, B, SA, SB. The swap
        # permutes it. In the B-occupancy form the real B-SB entry cancels
        # against its transpose since their coefficients differ by i.
        projections = np.array([[0, 0, 0, 0], [0, 1, sqrt(h), 0],
                                [0, sqrt(h), lower, 0], [0, 0, 0, 1-arrived]])
        control = np.eye(4)[[2, 3, 0, 1]]
        step = expm(-.5j*gain*(np.eye(4)-control))
        d = h/(1+h)
        for sign, bank in zip((-1, 1), row["phase"][1:], strict=True):
            vec = np.array([sqrt(1-d), sign*1j*sqrt(d), 0, 0])
            density = np.outer(vec, vec.conj())
            if mark:
                density = np.diag(np.diag(density))
            expected = np.trace(projections@step@density@step.conj().T).real
            assert abs(bank[2]/sum(bank[1:])-expected) < 2e-6
