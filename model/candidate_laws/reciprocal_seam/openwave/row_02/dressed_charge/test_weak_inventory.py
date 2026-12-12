"""Check the colour inventory by independent contractions on the two placement copies."""

from math import sqrt

import numpy as np
from scipy import sparse

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_inventory as w

c, rail = w.c, w.rail


def test_all_placements_and_the_signed_filter():
    assert w.WORDS.shape == (15840, 5)
    np.testing.assert_array_equal(w.WORDS[w.SWAP, 3:], w.WORDS[:, [4, 3]])
    g, tetra = c.angular.actions()
    assert len(g) == 60 and len(tetra) == 12
    assert any(tuple(p[list(rail.PORTS)]) == rail.PORTS[::-1] and set(p[[2, 6]]) == {2, 6}
               for p in g)
    q, b, operators = w.chamber()
    assert b.shape == (15840, 660)
    for sign in (-1, 1):
        col = b+sign*b[w.SWAP]
        assert (col.T@col != 24*sparse.eye(660)).nnz == 0
        assert (col[q] != sparse.eye(660)).nnz == 0
        for p in tetra:
            assert (w.move(p)@col != col).nnz == 0
        for m in operators[1:]:
            assert (operators[0]@(m@col) != m@(operators[0]@col)).nnz == 0
    a, d = np.split(w.source(), 2, axis=1)
    mask = 1-2*np.isin(w.WORDS[:, 4, None], [2, 6])
    np.testing.assert_array_equal(w.source(True), mask*w.source())
    incoming = (a+sqrt(5)*d)/(3*sqrt(3840))
    prob, uniform = rail.preparation()
    np.testing.assert_allclose(incoming.T@incoming, prob*np.eye(2), atol=1e-14)
    direct = incoming.reshape(1980, 8, 2).sum(axis=1)/sqrt(8)
    np.testing.assert_allclose(direct, uniform, atol=1e-14)


def test_certified_levels_and_the_placement_copy_not_used_by_the_uniform_reader():
    rows = w.certificate()
    assert [(r["pairs"], r["parity"], r["sign"]) for r in rows] == [
        (24, -1, 1), (40, 1, 1), (33, 1, 1), (33, 1, -1)]
    assert rows[0]["rails"][1] == rows[1]["rails"][1] == 0
    assert abs(rows[0]["twice"]/1e11-(11-sqrt(5))) < 1e-10
    assert abs(rows[1]["twice"]/2e11-4.46974667552) < 1e-10
    assert rows[2]["twice"] == rows[3]["twice"]
    _, m, _ = rail.channel()
    odd = -m@(np.eye(2)+8*rail.X)/(7*sqrt(63))
    complete, _ = w.instrument()
    gram = m.T@m+odd.T@odd
    np.testing.assert_allclose(complete.T@complete, gram, atol=1e-14)
    hadamard = (rail.X+rail.Z)/sqrt(2)
    for i, block in enumerate(np.split(complete, 2)):
        rotated = block@hadamard
        np.testing.assert_allclose(rotated.T@rotated, np.diag(rows[2+i]["rails"]), atol=1e-9)
    assert np.linalg.eigvalsh(gram)[0] > .01037
    phase = w.instrument(phase=True)[0]@hadamard
    np.testing.assert_allclose(phase.T@phase, np.diag(rows[1]["phase"]), atol=1e-9)
    assert min(rows[1]["phase"]) > .00042
    # No extra gate can distinguish the rails at the common uniform price.
    common = np.repeat(c.line_basis(0)/sqrt(8), 8, axis=0)
    np.testing.assert_allclose(common[w.SWAP], common, atol=1e-12)
    phase = common.T@w.source(True)
    np.testing.assert_allclose(phase[:, ::2], phase[:, 1::2], atol=1e-12)


def test_full_angular_readout_with_two_independent_reflection_planes():
    # Build the two-dimensional dilation for each eigenvalue and power the
    # actual product of reflections. This comparison uses no angle formula.
    basis = np.repeat(c.line_basis(1)/sqrt(8), 8, axis=0)
    q = np.column_stack([sqrt(4/7)*(basis+basis[w.SWAP]), sqrt(4/9)*(basis-basis[w.SWAP])])
    charged = np.array([np.isin(w.WORDS[:, 3:], i).any(axis=1) for i in range(12)])
    raw = np.zeros((4, 8, 8))
    for (i, j), row in zip(c.moment.cur.EDGES, c.moment.rows().T, strict=True):
        x = w.exchange(i, j)@q
        r = q[charged[i]].T@x[charged[i]]
        raw += row[:, None, None]*(r-r.T)/sqrt(30)
    assert abs(raw[:, :4, 4:]).max() < 1e-14
    for half in (False, True):
        signs = w.instrument(half)[1]
        factors = []
        for a, n in zip((raw[0], raw[1], raw[3]), (1153, 1153, 24775), strict=True):
            eig, vec = np.linalg.eigh(1j*a/(1+half))
            weights = []
            for v in eig:
                off = sqrt(1-v*v)
                step = np.array([[v, off], [-off, v]])
                weights.append(np.linalg.matrix_power(step, n)[0, 0])
            factors.append((vec*weights)@vec.conj().T)
        for actual, slow in zip(signs, factors[:2], strict=True):
            np.testing.assert_allclose(actual, -factors[-1]@slow, rtol=0, atol=2e-11)
            assert np.linalg.norm(actual, 2) <= 1


def test_unfiltered_directions_and_gain_control():
    rng = np.random.default_rng(w.SEED)
    common, copied, half = w.bank(rng), w.bank(rng, marked=True), w.bank(rng, half=True)
    for row in (common, copied, half):
        assert np.sum(row["signs"])+row["blocked"]+row["refused"] == rail.TRIALS
        assert row["rate"][0] < .010595 < row["rate"][1]
    assert common["least_rate_lower"] > .01034 and common["score"][0] > 2.76
    assert 1.3 < copied["score"][0] < copied["score"][1] < 1.4
    assert -1.4 < half["score"][0] < half["score"][1] < -1.3
    changed = w.bank(rng, phase=True)
    assert changed["least_rate_lower"] > .00041 and changed["score"][0] > 2.3
    for row in (w.bank(rng, marked=True, phase=True), w.bank(rng, half=True, phase=True)):
        assert row["score"][1] < 1.2
