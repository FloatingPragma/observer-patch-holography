"""Integer operator checks for the current meter and independent kick dynamics."""
import numpy as np
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import orbital_current as c

ob = c.ob


def multiply(x, y):
    """Multiply matrix coefficients in the basis 1, sqrt(2), sqrt(5), sqrt(10)."""
    out = np.zeros_like(y)
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            out[i ^ j] += (1, 2, 5, 10)[i & j]*(a@b if a.ndim == 2 else a*b)
    return out


def test_exact_projected_current():
    # Build 10/(i sin(72°)) times the weighted current, and
    # 5/(i sin(72°)) times the Fourier sign. Axis zero suffices by covariance.
    chart = ob.marker.geometry()[1][::2]
    assert set(chart[:, 0]) == set(range(12))
    h, p, _ = ob.chamber()
    d = (h-10*ob.UNIT)@p
    zero = 0*p
    for frame, r in zip(ob.marker.frame_turns.identity.oriented_cell_frames(), (1, -1), strict=True):
        norm = frame[:, 0].dot(frame[:, 0])
        ratio = sp.Integer(1) if r == 1 else (1+sp.sqrt(5))/2
        # The positive root sin(72°) = ratio * sqrt(norm) / 2.
        assert sp.expand(ratio**2*norm/4-(5+sp.sqrt(5))/8) == 0
        j = np.zeros((4, 132, 132), dtype=np.int64)
        for (u, v), swap in zip(c.EDGES, c.exchanges(), strict=True):
            det = frame[:, 0].dot(frame[:, u].cross(frame[:, v]))
            expr = sp.expand(sp.radsimp(10*det/(ratio*norm**2)))
            b = expr.coeff(sp.sqrt(5))
            a = sp.expand(expr-b*sp.sqrt(5))
            assert sp.expand(expr-int(a)-int(b)*sp.sqrt(5)) == 0
            mask = (c.WORD[:, 0] == u).astype(int)
            comm = (mask[:, None]-mask)*ob.UNIT[swap]
            j[0] += int(a)*comm
            j[2] += int(b)*comm
        f = np.zeros_like(j)
        perm = np.arange(132)
        # 2 sin(2*pi*k/5)/sin(2*pi/5) for k=0,...,4.
        coeffs = [(0, 0), (2, 0), (-1, 1), (1, -1), (-2, 0)]
        for t in range(5):
            for k in ([1, 3] if r == 1 else [1, 2]):
                a, b = coeffs[k*t % 5]
                f[0] -= a*ob.UNIT[perm].T
                f[2] -= b*ob.UNIT[perm].T
            perm = perm[ob.axes()[0]]
        for s in (-1, 1):
            # B = 240 P_s. A rationalized computation has no phase approximation.
            big = np.array([2*p, s*d, zero, zero], dtype=np.int64)
            inverse = np.array([4, -3*s, 0, -s*r], dtype=np.int64)
            actual = multiply(inverse, multiply(big, multiply(j, big)))
            np.testing.assert_array_equal(actual, 480*multiply(f, big))


def test_reciprocal_current_and_odd_work():
    h2 = ob.chamber()[0]
    phase = np.random.default_rng(42).uniform(-3, 3, (2, 12))
    for sign, bank in c.run().items():
        for fast, label in enumerate(("slow", "fast")):
            rho = c.opening(sign, fast)
            rates = c.pulse(rho)
            readings = bank[label]["response"]
            other = readings[1-fast]
            expected = 1/(4-sign*(3*np.sqrt(2)+(1-2*fast)*np.sqrt(10)))
            assert readings[fast][0] < expected < readings[fast][1]
            assert other[0] < 0 < other[1]
            for k, ((i, j), swap) in enumerate(zip(c.EDGES, c.exchanges(), strict=True)):
                u = (ob.UNIT+1j*ob.UNIT[swap])/np.sqrt(2)
                out = (u@rho@u.conj().T).diagonal().real
                assert abs(out[c.WORD[:, 0] == i].sum()-rates[k, 0]) < 1e-12
                assert abs(out[c.WORD[:, 0] == j].sum()-rates[k, 1]) < 1e-12
        a = -(1+sign/np.sqrt(2))/120
        b = (1-sign/np.sqrt(2))/120
        p = c.line(sign)/4
        dial = phase[0, c.WORD[:, 0]]+phase[1, c.WORD[:, 1]]
        kicked = np.exp(1j*dial)
        direct = np.trace(h2@(kicked[:, None]*p*kicked.conj()-p)).real/2
        i, j = zip(*c.EDGES)
        da, db = phase[:, i]-phase[:, j]
        predicted = a*(2-np.cos(da)-np.cos(db))+b*(1-np.cos(da-db))
        assert abs(direct-predicted.sum()) < 1e-12
        for key, work, blank in (("lower", 5*(a+b), 0.), ("both", 10*a, -.125)):
            row = bank[key]
            assert abs(row["work"]-work) < row["excess_error"]/2
            assert abs(row["reference"]-blank) < row["excess_error"]/2
            assert abs(row["excess"]-(work-blank)) < row["excess_error"] < .00060
        control = bank["push"]
        assert abs(control["slope"]-10*(a+b)) < control["radius"]
        lo, hi = control["inertia"]
        assert lo < -sign*6*np.sqrt(2) < hi
        np.testing.assert_allclose(np.array(control["survival"])/c.N, .75, atol=c.RADIUS, rtol=0)


def test_no_retained_acceleration_on_either_line():
    _, p, _ = ob.chamber()
    adj = ob.marker.geometry()[0]
    for cut in np.eye(12, dtype=int)+adj:
        mask = cut[c.WORD[:, 0]]
        np.testing.assert_array_equal(p@(mask[:, None]*p), 30*p)


def test_all_position_plates_and_joint_control():
    h, p, _ = ob.chamber()
    adj = ob.marker.geometry()[0]
    for slot in (0, 1):
        for i in range(12):
            q = p[:, c.WORD[:, slot] == i]
            np.testing.assert_array_equal(q@q.T, 5*p)
    # A two-position plate can stay on the selected space. Prove this
    # classification by the full support graph of the projector.
    near = adj[tuple(c.WORD.T)]
    assert np.array_equal(p*near, near[:, None]*p)
    assert np.bincount(p.diagonal()).tolist() == [12, 0, 0, 0, 120]
    for part in (0, 1):
        ids = np.flatnonzero((p.diagonal() > 0) & (near == part))
        graph = (p[np.ix_(ids, ids)] != 0).astype(int)
        assert len(ids) == 60 and np.all(graph@graph > 0)
    d = (h-10*ob.UNIT)@p
    # P_s A P_s = (1-s/sqrt(2))/2 P_s for adjacency A.
    for sign in (-1, 1):
        u, v = 2*p, sign*d
        np.testing.assert_array_equal((u*near)@u+2*(v*near)@v, 120*(u-sign*v))
        np.testing.assert_array_equal((u*near)@v+(v*near)@u, 120*v-60*sign*u)


def test_recover_after_sharp_charge_position_and_substitution():
    # Entire incoming subspace, without selecting a line or an orientation.
    p = ob.chamber()[1]/60
    for x in range(12):
        # Bring port x to B's mouth and route an independent double from
        # A into that slot. Undo the local routing with the upper unmarked.
        for _, u in c.WORD[c.WORD[:, 0] == x]:
            w = [0]*12
            w[x], w[u] = 5, 4
            w[10], w[x] = w[x], w[10]
            swap = ob.ladder.source.route.swap_term(6, w[10], 3)
            assert swap.flux == 3 and swap.left == 5
            w[10] = swap.right
            w[10], w[x] = w[x], w[10]
            assert w.index(4) == u and w.index(6) == x
        out, leak = c.restore(x, p)
        np.testing.assert_allclose(out, p, atol=1e-14, rtol=0)
        np.testing.assert_allclose(leak, 0, atol=1e-14, rtol=0)
