"""Integer comparison with the full weak words and an independent rotation quotient."""

from functools import cache
from itertools import combinations

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply
from sympy import Matrix, Poly, Symbol, eye

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_orbital as w


@cache
def words():
    index = {word: i for i, word in enumerate(w.WORDS)}
    triples = {word: i for i, word in enumerate(combinations(range(12), 3))}
    lower = np.zeros((220, 660), dtype=int)
    for i, word in enumerate(w.WORDS):
        lower[triples[tuple(sorted(word))], i] = 1

    def turn(p):
        return np.array([index[p[i], *sorted((p[j], p[k]))] for i, j, k in w.WORDS])

    def cost(edges):
        targets = []
        for i, j in edges:
            p = np.arange(12)
            p[i], p[j] = j, i
            targets.append(turn(p))
        rows = np.concatenate(targets)
        cols = np.tile(np.arange(660), len(targets))
        entries = np.ones_like(rows)
        return coo_matrix((np.r_[entries, -entries], (np.r_[cols, rows], np.tile(cols, 2))),
                          shape=(660, 660)).tocsr()

    chart = w.ob.marker.geometry()[1][::2]
    return (lower, np.array([turn(p) for p in chart]), turn(w.ob.chamber()[2]),
            cost(w.ob.marker.frame_turns.CELL_SEAMS), cost(w.PAIRS))


def test_doublet_quartet_and_selectors():
    lower, rotations, inverse, internal, total = words()
    h, c, z = w.chamber()
    d = h-10*np.eye(66, dtype=int)
    assert np.array_equal(c, c.T) and np.array_equal(c@c, 30*c)
    assert np.trace(c) == 240
    assert np.array_equal(d@c, c@d)
    assert np.array_equal(d@d@c, 10*c)
    incidence = np.array([[p in pair for pair in w.PAIRS] for p in range(12)], dtype=int)
    assert not (incidence@c).any()
    # On a triple, the off-diagonal ones interchange the minority through a weak flip.
    raising = lower.T@lower-np.eye(660, dtype=int)
    assert not (lower@z).any()
    assert np.array_equal(raising@z, -z)
    assert np.array_equal(internal@z, z@h)
    assert np.array_equal(z.T@z@c, 66*c)
    assert np.array_equal(total@(z@c), 22*(z@c))
    assert np.array_equal((z@c)[inverse], -z@c)
    # A fully symmetric assignment on every triple has the same lines.
    triples = np.array([[set(pair) <= set(t) for pair in w.PAIRS]
                        for t in combinations(range(12), 3)], dtype=int)
    quartet = lower.T@triples
    assert np.array_equal(internal@quartet, quartet@h)
    assert np.array_equal(quartet.T@quartet@c, 24*c)
    assert np.array_equal(raising@quartet, 2*quartet)
    chart = w.ob.marker.geometry()[1][::2]
    for p, r in zip(chart, rotations, strict=True):
        perm = [w.PAIRS.index(tuple(sorted((p[i], p[j])))) for i, j in w.PAIRS]
        assert np.array_equal(z[r], z[:, np.argsort(perm)])
        assert np.trace(c[perm]) == 60*w.ob.character(p)
        assert np.trace((d@c)[perm]) == 0
    # A lower weak doublet outside the selected rotation type.
    direction = np.array(w.ob.marker.frame_turns.identity.oriented_cell_frames()[0].evalf(), float)[0]
    light = np.array([2*direction[i]-direction[j]-direction[k] for i, j, k in w.WORDS])
    np.testing.assert_allclose(internal@light, (5-np.sqrt(5))*light, rtol=0, atol=1e-12)
    np.testing.assert_allclose(lower@light, 0, atol=1e-12)


def test_lowest_allowed_line():
    lower, rot, inverse, internal, total = words()
    # The normalizer of the three commuting half turns fixes a letter of A5.
    group = w.ob.marker.geometry()[1][::2]
    half = np.array([p for p in group if w.ob.character(p) == 0])
    axes = {tuple(p) for p in half if np.array_equal(p[half[0]], half[0][p])}
    assert len(axes) == 3
    subgroup = [i for i, p in enumerate(group)
                if all(tuple(p[list(t)][np.argsort(p)]) in axes for t in axes)]
    assert sorted(w.ob.character(group[i]) for i in subgroup) == [0]*3+[1]*8+[4]

    def orbits(perms):
        least = perms.min(axis=0)
        return (least[:, None] == np.unique(least)).astype(int)

    base = orbits(rot[subgroup])
    constraints = [lower@base, orbits(rot).T@base]
    t = Symbol("t")
    for parity in (1, -1):
        a = Matrix(np.vstack([*constraints, base[inverse]-parity*base]))
        v = Matrix.hstack(*a.nullspace())
        assert v.shape == (55, 14)
        dual = (v.T*v).inv()*v.T

        def restriction(action):
            image = action@base
            small = image[base.argmax(axis=0)]
            assert np.array_equal(base@small, image)
            full = Matrix(small)*v
            block = dual*full
            assert v*block == full
            return block

        # The all-pair selector has two copies at 22 in either inversion sector.
        assert Poly(restriction(total).charpoly(t).as_expr(), t) == Poly(
            (t-22)**2*(t-24)**2*(t-33)**10, t)
        # det(t + 2K - 7) has positive coefficients after the indicated factor.
        poly = Poly((7*eye(14)-restriction(internal)).charpoly(t).as_expr(), t)
        if parity == -1:
            poly = poly.exquo(Poly((t+3)**2-10, t))
        assert all(coef > 0 for coef in poly.all_coeffs())


def test_preparation_and_two_signs():
    h, c, z = w.chamber()
    dc = h@c-10*c
    for x in range(12):
        u = w.ob.reference(x)
        raw = np.rint(w.source(x, u)*np.sqrt(24)).astype(int)
        np.testing.assert_allclose(raw/np.sqrt(24), w.source(x, u), atol=1e-14)
        assert np.array_equal(raw.T@raw, 22*(u.T@u))
        j = np.array([u[i]+u[k] if x in (i, k) else np.zeros(4, int) for i, k in w.PAIRS])
        assert np.array_equal(c@z.T@raw, 33*c@j)
        adj, chart, _ = w.ob.marker.geometry()
        y = np.flatnonzero(adj[x])[0]
        r = next(p for p in chart if p[x] == x and adj[y, p[y]])
        step = np.eye(12, dtype=int)[r]
        b = step+step.T-step@step-step.T@step.T
        assert np.array_equal(b@b@u, 5*u)
        metric = Matrix(u.T@u).inv()
        assert (metric*Matrix(u.T@b@u)).trace() == 0
        assert np.array_equal(j.T@c@j, 5*(u.T@u))
        assert np.array_equal(j.T@dc@j, -5*(u.T@b@u))
        for s, line in zip((-1, 1), w.select(w.source(x, u))[2], strict=True):
            bins = w.signs(x, z@line/np.sqrt(66))
            weights = np.array([v.conj().T@v for v in bins])
            attenuation = np.array([0, 1, -1, -1, 1])*s
            filtered = np.where(attenuation == -1, 3-2*np.sqrt(2), 1)
            np.testing.assert_allclose(filtered@weights.reshape(5, -1),
                                       (11*(1-1/np.sqrt(2))/192*(u.T@u)).ravel(),
                                       atol=1e-12, rtol=0)


def test_stored_singlet_and_clear_gateway():
    # Directly exchange ordered positions on every antisymmetric pair.
    adj = w.ob.marker.geometry()[0]
    lap = 5*np.eye(12, dtype=int)-adj
    basis = np.zeros((66, 12, 12), dtype=int)
    for row, (i, j) in enumerate(w.PAIRS):
        basis[row, i, j], basis[row, j, i] = 1, -1
    action = np.zeros_like(basis)
    for i, j in w.ob.marker.frame_turns.CELL_SEAMS:
        p = np.arange(12)
        p[i], p[j] = j, i
        action += basis-basis[:, p][:, :, p]
    assert np.array_equal(action, lap@basis+basis@lap)
    # For each x the contraction of the delivered column against Z vanishes
    # if both the gateway row and every row sum vanish.
    _, c, z = w.chamber()
    for x in range(12):
        raw = np.array([basis[:, i, j+k-x] if x in (j, k) else np.zeros(66, int)
                        for i, j, k in w.WORDS])
        div = basis.sum(axis=1)-basis[:, x, :]
        jx = np.array([div[:, j] if i == x else div[:, i] if j == x else np.zeros(66, int)
                       for i, j in w.PAIRS])
        assert np.array_equal(c@z.T@raw, 3*c@jx)


def test_full_clock_and_counts():
    _, _, _, internal, _ = words()
    _, _, z = w.chamber()
    for bank in w.run()["banks"].values():
        x = bank["port"]
        src = w.source(x, w.ob.reference(x)[:, 0]/2)
        accepted = z@w.select(src)[1]/np.sqrt(66*w.KEEP)
        counts = bank["selection"]
        assert 0 < counts["accepted"] < counts["vacant"] < counts["upper"] < w.SHOTS
        assert np.sum(counts["counts"]) == counts["accepted"]
        for s, row in zip((-1, 1), counts["counts"], strict=True):
            assert row[0] == 0
            same = (row[1]+row[4])/sum(row)
            assert abs(same-(1-s/np.sqrt(2))/2) < .00004
        for tag, gain in (("ordinary", 1.), ("half", .5)):
            meter = bank[tag]
            assert meter["third_error"] < .00003
            for s, (lo, hi) in zip((-1, 1), meter["energies"], strict=True):
                assert lo < gain*(2+s*np.sqrt(10)/2) < hi
            arrived = expm_multiply(-1.5j*gain*internal, accepted)
            expected = np.vdot(arrived, src)*np.exp(3j*(bank["field"]-3*gain))
            a, b, c, d = meter["counts"][-1]
            assert abs(complex(c-a, d-b)/w.SHOTS-expected) < 3*w.ob.RADIUS
