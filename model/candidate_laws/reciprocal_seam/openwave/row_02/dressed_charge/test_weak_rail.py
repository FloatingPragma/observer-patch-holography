"""Cross-check the rail channel on individual labels, current arms and private references."""

from itertools import permutations
import json
from math import sqrt

import numpy as np

from . import weak_rail as r

c = r.c


def test_replay():
    result = json.loads(r.OUT.read_bytes())
    assert r.run() == result
    assert result["source"] == json.loads(c.OUT.read_bytes())["source"]
    for panel, price_bin in (("00", 11535), ("11", 13080)):
        assert r.routes(panel).dot(r.routes(panel)) == 12
        for marked, row in enumerate(result["settings"][panel]["banks"]):
            assert row["marked"] == marked
            assert row["unavailable"]+row["other"]+row["arrivals"] == r.TRIALS
            assert np.sum(row["pairs"]) == row["arrivals"]
            assert row["bin"] == price_bin
            assert 2.2094 < row["price"][0] < 2.211852 < row["price"][1] < 2.2144
            assert row["rate"][0] < .0103777961 < row["rate"][1]
            score = row["score"]
            assert score[0] < (sqrt(2) if marked else 2.8279521) < score[1]
            if marked:
                assert score[1] < 1.4172 and "least_rate_lower" not in row
            else:
                assert score[0] > 2.8246
                assert .010085 < row["least_rate_lower"] < result["channel_extrema"][0]


def test_both_rails_against_labelled_insertions_and_currents():
    # Project the two raw preparations onto each angular line in the original words.
    # No D projection or exterior sign is used in the insertion or edge operation.
    words = np.array(list(permutations(range(12), 5)))
    rgb, l, d = words[:, :3], words[:, 3], words[:, 4]
    adj = c.angular.w.ob.marker.geometry()[0]
    eye = np.eye(12)
    # Independent projector by interpolation at the four adjacency eigenvalues.
    slow = (adj-5*eye) @ (adj+eye) @ (adj+sqrt(5)*eye) / ((sqrt(5)-5)*(sqrt(5)+1)*2*sqrt(5))
    raw = np.linalg.det(np.column_stack([np.ones(12), slow[:, r.PORTS]])[rgb])
    # Each ordered RGB triple occurs 9*8 times. D was uniform on nine places.
    raw /= np.linalg.norm(raw)/sqrt(8)
    free = ~np.isin(rgb, r.PORTS).any(axis=1) & ~np.isin(d, r.PORTS)
    source = (raw*free)[:, None]*(l[:, None] == r.PORTS)
    available, m, _ = r.channel()
    np.testing.assert_allclose(source.T @ source, np.eye(2)*available, atol=1e-13, rtol=0)
    rank = {tuple(t): i for i, t in enumerate(c.TRIPLES)}
    where = np.array([rank[tuple(t)] for t in np.sort(rgb, axis=1)])*9+l-(rgb < l[:, None]).sum(axis=1)
    sign = np.sign((rgb[:, 1]-rgb[:, 0])*(rgb[:, 2]-rgb[:, 0])*(rgb[:, 2]-rgb[:, 1]))
    for line in (0, 1, 2):
        basis = c.line_basis(line)[where]*sign[:, None]/sqrt(48)
        projected = basis.T @ source
        if line == 1:
            np.testing.assert_allclose(projected, m, atol=1e-13, rtol=0)
            full = basis
        else:
            assert np.linalg.norm(projected[:, 0]) > .05
            np.testing.assert_allclose(projected[:, 0], projected[:, 1], atol=2e-13, rtol=0)

    address = 12**np.arange(5)
    keys = np.full(12**5, -1)
    keys[words @ address] = np.arange(len(words))
    operators = []
    for i, j in c.moment.cur.EDGES:
        p = np.arange(12)
        p[i], p[j] = j, i
        swap = keys[p[words] @ address]
        assert swap.min() >= 0
        phase = (1-2*(l == i))[:, None]
        arm = ((phase*full)[swap]-phase*full[swap])/2
        operators.append(full.T @ arm)
    a = 1j*np.einsum("ab,bij->aij", c.moment.rows(), operators)/sqrt(30)
    x, y, _, fast = a/(np.linalg.norm(a, axis=(1, 2), keepdims=True)/2)
    np.testing.assert_allclose([x@fast, y@fast], r.spin(), atol=1e-11, rtol=0)


def test_reference_and_hidden_record():
    _, m, _ = r.channel()
    psi = m.T.ravel()/np.linalg.norm(m)
    rho = np.outer(psi, psi)
    # A private copy at R with no postselection or change of energy.
    hidden = rho*np.kron(np.eye(2), np.ones((4, 4)))
    for marked, state in enumerate((rho, hidden)):
        table = r.joint(marked)
        for i, a in enumerate(r.AXES):
            for j, b in enumerate(r.spin()):
                for v, w in np.ndindex(2, 2):
                    effect = np.kron(np.eye(2)+(-1)**v*a, np.eye(4)+(-1)**w*b)/4
                    assert abs(np.trace(state@effect)-table[i, j, v, w]) < 1e-12
    np.testing.assert_allclose(r.joint(0).sum(axis=2), r.joint(1).sum(axis=2), atol=1e-13)
    for table in (r.joint(0), r.joint(1)):
        np.testing.assert_allclose(table.sum(axis=3)[:, 0], table.sum(axis=3)[:, 1], atol=1e-13)
        for k in (1, 2):
            np.testing.assert_allclose(table.sum(axis=2)[0], table.sum(axis=2)[k], atol=1e-13)
    for marked in (0, 1):
        # The reference conditional on acceptance reconstructs the success
        # operator up to a transpose. The discarded record erases off-diagonals.
        p = np.sum(m*m)/2
        means = 2*r.joint(marked)[:, :, 0].mean(axis=1).sum(axis=1)-1
        g = p*(np.eye(2)+np.einsum("a,aij->ij", means, r.AXES)).T
        truth = m.T @ m
        if marked:
            truth = np.diag(truth.diagonal())
        np.testing.assert_allclose(g, truth, atol=1e-13, rtol=0)


def test_input_independent_filter_preserves_complex_phase():
    _, m, before = r.channel()
    assert np.linalg.norm(before, 2) <= 1+1e-14
    z, x = r.spin()
    for v in (np.array([1, 0]), np.array([1, -1])/sqrt(2), np.array([1, 1j])/sqrt(2),
              np.array([3j, 2+1j])/sqrt(14)):
        out = m @ before @ v
        p = np.vdot(out, out).real
        assert .01010884 < p < .01010886
        for a, b in zip((z, x, -1j*z@x), (r.Z, r.X, -1j*r.Z@r.X), strict=True):
            assert abs(np.vdot(out, a @ out)/p - np.vdot(v, b @ v)) < 1e-11
