"""Cross-check on face variables, raw signed links and independent current traces."""
from math import sqrt

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.electric import swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import orbital_field as f


@pytest.fixture(scope="module")
def records():
    return f.run()


def inside(bounds, value):
    assert bounds[0] <= value <= bounds[1]


def test_face_quantization_and_loop(records):
    div, c, cov, weights, loop = f.chart()
    assert f.measure.carrier()[1][loop] == (0, 7, 10)
    assert np.linalg.norm(div@weights) < 1e-14
    assert np.max(abs(f.overlap()-.9478053678967719)) < 1e-13
    # In face variables p = C^T a. The covariance of p is kappa * P.
    w, u = np.linalg.eigh(c.T@c)
    assert abs(w[0]) < 1e-12 and w[1] > .1
    omega = np.sqrt(w[1:]*(1-w[1:]/36))
    p = (u[:, 1:]*(w[1:]/(2*omega)))@u[:, 1:].T
    assert np.linalg.norm(c.T@cov@c-2*p) < 1e-12
    for name, row in records["loops"].items():
        x = float(name)
        z, area = f.calibration(x)
        assert abs(z-np.exp(1j*x*area-p[loop, loop]/4)) < 1e-12
        inside(row["field"], x)


@pytest.mark.parametrize("size", (132, 660))
def test_every_crossing_and_full_longitudinal_change(size):
    occupied, moves = f.placements(size)
    div, c, *_ = f.chart()
    loc = np.linalg.pinv(div)
    longitudinal = -3*(loc@occupied.T)
    for k, (i, j) in enumerate(f.cur.EDGES):
        moved = moves[k]
        assert np.array_equal(moved[moved], np.arange(size))
        write = np.array([swap_term(5*int(a), 5*int(b)).flux
                          for a, b in occupied[:, [i, j]]])
        assert np.array_equal(occupied[moved, i], occupied[:, j])
        # Every residual can be carried by a zero-divergence field displacement.
        delta = longitudinal[:, moved]-longitudinal
        delta[k] -= write
        assert np.max(abs(div@delta)) < 1e-12
        assert np.max(abs(c.T@delta+np.outer(c[k], write))) < 1e-12


@pytest.mark.parametrize("s", (-1, 1))
def test_current_and_response_from_old_exact_identities(s, records):
    bank = records["lines"][s]["balance"]
    inside(bank["magnetic"], f.overlap()[0]/(4-s*(3*sqrt(2)+sqrt(10))))
    inside(bank["inverse"], -s*f.overlap()[0]*sqrt(2)/6*(1-1/sqrt(5)))
    v = f.states(s)
    assert np.linalg.norm(v.conj().T@v-np.eye(4)) < 1e-12
    assert np.linalg.norm(v@v.conj().T-f.cur.line(s)) < 1e-12
    for x in (-.5, 0, .125, .5):
        h = f.compression(s, x)
        assert np.linalg.norm(h-np.diag(h.diagonal().real)) < 1e-13
        assert np.allclose(f.compression(s, -x), h[::-1, ::-1], atol=1e-13, rtol=0)


def test_one_trial_field_and_recoil_distinguish_the_weak_copy(records):
    div, _, _, w, _ = f.chart()
    frame = f.cur.ob.marker.frame_turns.identity.oriented_cell_frames()[0]
    rays = np.array(frame.evalf(), float).T
    rays /= np.linalg.norm(rays, axis=1)[:, None]
    d = rays@rays[f.AXIS]@div
    for name, trials in records["weak"].items():
        v = f.states(name)
        assert np.linalg.norm(v.conj().T@v-np.eye(4)) < 1e-12
        occ, moves = f.placements(len(v))
        # Use the input, its unshifted partner and the calibrated current.
        change = (occ@div).T
        for j, trial in zip((0, 2), trials, strict=True):
            pair = v[moves, j].conj()*v[:, j][None, :]
            current = (pair.imag*change).sum(axis=1)/2
            inverse = (pair.real*change**2).sum(axis=1)/2
            inside(trial["magnetic"], (w*f.overlap())@current)
            inside(trial["inverse"], (d**2*f.overlap())@inverse)
    held, weak, other = (records["weak"][k] for k in ("held", "doublet", "quartet"))
    for j in (0, 1):
        assert weak[j]["magnetic"][0] > other[j]["magnetic"][1]+.18
    assert weak[0]["inverse"][0]-held[0]["inverse"][1] > .16
    assert weak[1]["inverse"][1]-held[1]["inverse"][0] < .14


@pytest.mark.parametrize("s", (-1, 1))
def test_echo_with_refusals(s, records):
    bank = records["lines"][s]
    for name in ("slow", "fast"):
        a = bank["turns"]["0.5"][name]
        opposite = bank["turns"]["-0.5"][name]
        assert a["phase"][0] <= -opposite["phase"][0]
        assert a["phase"][1] >= -opposite["phase"][1]
        for ctrl in (bank["turns"]["0"], bank["neutral"]):
            inside(ctrl[name]["phase"], 0.)
        j = 1 if name == "slow" else 2
        for trial, strength in ((a, 1.), (bank["half"][name], .5)):
            assert all(sum(counts) == f.N for counts in trial["counts"])
            h = np.diag(f.compression(s, .5)).real
            t = strength/128
            angles = np.arctan(h*np.tan(t))
            total = f.REPEAT*(angles-angles[::-1])
            inside(trial["phase"], total[0]-total[j])
            survival = 1-np.sin(t)**2*(1-h**2)
            inside(trial["retained"], np.mean((survival*survival[::-1])[[0, j]]**f.REPEAT))
    assert np.sign(bank["turns"]["0.5"]["slow"]["phase"][0]) == s
    assert min(bank["turns"]["0.5"]["fast"]["phase"]) > .01


def test_outgoing_probe_by_products_of_mode_displacements(records):
    div, c, _, w, _ = f.chart()
    lam, u = np.linalg.eigh(c.T@c)
    lam = lam[1:]
    basis = (c@u[:, 1:])/np.sqrt(lam)
    theta = 2*np.arcsin(f.H*np.sqrt(lam)/2)
    width = np.sqrt(f.KAPPA*f.H/(2*np.sin(theta)))
    read = .08j*width*(w@basis)*np.exp(1j*theta)

    def weyl(a, b):
        return np.exp(1j*np.vdot(b, a).imag-np.linalg.norm(a+b)**2/2)

    # In a final word the two possible amplitudes reached it via identity
    # or the selected swap. Include each diagonal and both cross terms.
    measure = {}
    for j in range(30):
        for d in (-1, 0, 1):
            step = -3j*d*width*basis[j]/f.KAPPA
            diag = np.exp(2j*np.vdot(step, read).imag-np.linalg.norm(read)**2/2)
            measure[j, d] = (diag, weyl(read, step), weyl(-step, read))
    for sign, bank in records["radiation"].items():
        v = f.states(sign)
        locations, perm = f.placements(len(v))
        source = (locations@div).T
        total = np.zeros((2, 4), dtype=complex)
        for j in range(30):
            for d in (-1, 0, 1):
                mask = source[j] == d
                # Incoming swap coefficient for each final basis word.
                a, b = v[perm[j, mask]], v[mask]
                full, forward, reverse = measure[j, d]
                base = abs(a)**2*np.exp(-np.linalg.norm(read)**2/2)+abs(b)**2*full
                cross = 1j*(a.conj()*b*forward-b.conj()*a*reverse)
                total += np.stack((base+cross, base-cross)).sum(axis=1)/60
        for k, row in enumerate(bank):
            bits = f.field_bit(sign, k, .08)
            np.testing.assert_allclose((1+total[:, k].imag)/2, bits, atol=1e-13, rtol=0)
            inside(row["difference"], bits[0]-bits[1])
            derivative = np.subtract(*f.field_bit(sign, k, 1e-5))*30/1e-5
            if sign in records["weak"] and k in (0, 2):
                inside(records["weak"][sign][k//2]["magnetic"], derivative)
