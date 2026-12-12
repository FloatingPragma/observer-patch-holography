"""Audit turns and energy using the two separate marker locations."""
import numpy as np
import pytest
from scipy.linalg import expm
from sympy import SparseMatrix, Symbol, expand

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import marker_turn as m


def operator():
    adj = np.zeros((240, 240), dtype=int)
    n = m.wiring()
    for x, y in m.frame_turns.CELL_SEAMS:
        for i in range(4):
            for j in range(5):
                a = x*20+5*i+j
                b = y*20+5*((i+n[x, y]) % 4)+(j+n[x, y]) % 5
                adj[a, b] = adj[b, a] = 1
    assert np.all(adj.sum(axis=0) == 5)
    return adj


def test_two_markers_and_exact_integer_spectrum():
    graph, _, faces = m.geometry()
    assert len(set(m.CYCLES[0]+m.CYCLES[1])) == 9
    for ring in m.CYCLES:
        assert all(graph[x, y] for x, y in m.boundary(ring))
    assert len(faces) == 20
    for root in range(20):
        s = m.wiring(root)
        assert np.all(s == -s.T)
        assert all(sum(s[x, y] for x, y in m.boundary(f)) % 20 == 1 for f in faces)
    x = Symbol("x")
    poly = ((x**2-25)*(x**2-1)**5*(x**2-5)**34
            *((x**2+5)**2-25*x**2)**6*((x**2+1)**2-9*x**2)**10
            *(x**4-25*x**2+125)**4*(x**4-10*x**2+5)**8*(x**4-5*x**2+5)**12)
    assert SparseMatrix(operator()).charpoly(x).as_expr() == expand(poly)


def test_ordinary_inversion_and_sharp_spread():
    a = m.geometry()[0]
    eye = np.eye(12, dtype=int)
    frame = np.array(m.frame_turns.identity.oriented_cell_frames()[0].evalf(), float).T
    p = eye[(frame@frame.T).argmin(axis=1)]
    np.testing.assert_array_equal(a@a@a-4*a@a-5*a+10*eye, 10*p)
    x = Symbol("x")
    poly = (x-5)*(x+1)**5*(x*x-5)**3
    assert SparseMatrix(a).charpoly(x).as_expr() == expand(poly)
    h = (5*eye-a)/2
    vals, vecs = np.linalg.eigh(a)
    odd = vecs[:, np.isclose(vals, -np.sqrt(5))]
    # For every gateway, construct a closest pair attaining the imbalance inequality.
    for port in range(12):
        sign = np.where(frame@frame[port] > 0, 1, -1)
        np.testing.assert_array_equal(sign, 2*(a+eye)[port]-1)
        np.testing.assert_array_equal(np.diag(sign)@p, -p@np.diag(sign))
        # Select a vector in the -sqrt(5) space orthogonal to the hemisphere sign.
        v = odd@np.linalg.svd(sign[None, :]@odd)[2][-1]
        w = sign*v
        np.testing.assert_allclose(h@w, 3*w, rtol=0, atol=1e-12)
        psi = (v+2*w)/np.sqrt(5)
        d = psi@(sign*psi)
        spread = np.linalg.norm(h@psi-(psi@h@psi)*psi)
        assert abs(d-.8) < 1e-12
        assert abs(spread-(np.sqrt(5)-1)*d/4) < 1e-12


def test_all_lifts_and_halves():
    _, dest, _ = m.geometry()
    group = m.frame_turns.group()
    np.testing.assert_array_equal(dest[group.prod], dest[:, dest])
    for s in [m.wiring(), m.wiring(8), -m.wiring()]:
        c = np.array([m.correction(s, p) for p in dest])
        # Every product differs from the representative by one common
        # marker translation. No arbitrary port signs are supplied.
        offset = (c[:, dest]+c[None, :, :]-c[group.prod]) % 20
        assert np.all(offset == offset[:, :, 0, None])
        assert np.all(dest[32, dest[86]] == dest[86, dest[32]])
        assert np.all((offset[32, 86]-offset[86, 32]) % 20 == 10)
        for q in (1, 7, 13, 19):
            h = m.sector(s, q)
            ops = (np.eye(12)[dest]*np.exp(2j*np.pi*q*c[:, :, None]/20)).transpose(0, 2, 1)
            np.testing.assert_allclose(ops@h, h@ops, atol=1e-13)
            levels, v = np.linalg.eigh(h)
            assert levels[2]-levels[1] > .7 and abs(levels[1]-levels[0]) < 1e-13
            p = v[:, :2]@v[:, :2].conj().T
            np.testing.assert_allclose(np.diag(p), 1/6, atol=1e-14)
            # Compare the Bloch dot products with the independently
            # oriented port chart, without choosing a spin basis.
            ix = 0 if q in (1, 19) else 1
            r = np.array(m.frame_turns.identity.oriented_cell_frames()[ix].evalf(), float).T
            r /= np.linalg.norm(r, axis=1)[:, None]
            np.testing.assert_allclose(72*abs(p)**2-1, r@r.T, atol=1e-12)
    bad = m.wiring()
    bad[0, 1] += 1
    bad[1, 0] -= 1
    with pytest.raises(ValueError):
        for p in dest:
            m.correction(bad, p)


def test_full_selection_and_return():
    h = (5*np.eye(240)-operator())/2
    action = expm(-1j*h)
    filt = np.linalg.matrix_power((np.eye(240)+action)/2, m.ROUNDS)
    frame = np.array(m.frame_turns.identity.oriented_cell_frames()[0].evalf(), float).T
    for mouth in (1, 3, 10):
        for parity in (0, 1):
            # T^10 moves the first marker by two and leaves the second still.
            v = (filt[:, 20*mouth]+(-1)**parity*filt[:, 20*mouth+10])/2
            keep, components = m.select(m.wiring(), mouth, parity)
            assert abs((v.conj()@v).real/keep-1) < 1e-11
            v /= np.linalg.norm(v)
            a = v.reshape(12, 20)[mouth]
            b = (action@v).reshape(12, 20)[mouth]
            predicted = np.vdot(a, b)/np.linalg.norm(a)/np.sqrt(12)
            measured = m.return_signal(m.wiring(), components, parity, mouth)
            assert abs(measured-predicted) < 1e-12
            # Compare the same two count settings using full position and marker vectors.
            positive = frame@frame[mouth] > 0
            sign = 2*np.linalg.norm(v.reshape(12, 20)[positive])**2-1
            assert abs(sign-parity*(1+np.sqrt(5))/6) < 1e-11
            z = np.vdot(v, action@v)
            assert abs(z-np.vdot(components, m.dwell(m.wiring(), components, parity))) < 1e-12


def test_observer_records():
    data = m.run()
    target = (5-np.sqrt((25+np.sqrt(125))/2))/2
    for key, bank in data["single"].items():
        odd = bank["odd"]
        assert 2.11e-6 < odd["selection"] < 2.12e-6
        assert 0 < odd["selected"] < odd["partner"] < odd["trials"]
        assert odd["counts"][2] == m.N
        assert odd["hemisphere"]["ordinary_spread_floor"] > .16665
        assert odd["hemisphere"]["spread_upper"] < .045
        if int(key) == m.ladder.source.route.LEAD:
            assert odd["hemisphere"]["positive_ports"] == [0, 2, 6, 7, 10, 11]
        assert 2.616 < odd["ratio"][0] < (3+np.sqrt(5))/2 < odd["ratio"][1] < 2.620
        for arm in ("clock", "neutral"):
            lo, hi = odd[arm]["energy"]
            assert .3722 < lo < target < hi < .3746
            assert odd[arm]["refused"] > 0
        for tag in ("plain", "even"):
            assert bank[tag]["hemisphere"]["imbalance_lower"] == 0
            lo, hi = bank[tag]["clock"]["energy"]
            assert -.0016 < lo < 0 < hi < .0016
            assert bank[tag]["counts"][2] == 0
            assert bank[tag]["ratio"][0] < 1 < bank[tag]["ratio"][1]
    assert len(data["pairs"]) == 10
    for pair in data["pairs"]:
        assert .7382 < pair["energy"][0] < 2*target < pair["energy"][1] < .7559
