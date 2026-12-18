"""Calibrate recurring charge comparisons with the stationary prices of the same sweep."""

from dataclasses import dataclass

import numpy as np
from scipy.linalg import schur, svd

from . import charge as c
from . import replay

PAIRS = ((0, 1), (1, 2), (0, 2), (2, 3))
OUTER = (.7289431, .0686750, .7976181, .1602722)
INNER = (.9345009, -.0672408, .8672601, -.1229956)
REFERENCES = (OUTER, INNER, INNER, OUTER)
SEATS = ((5, 4, 1, 1), (8, 7, 8, 1), (0, 1, 0, 7), (3, 4, 7, 7))
PRICE_ERROR = 8e-6
RESIDUAL = 1e-10
LEAK = 1e-8
WIDTH = 2**22
REPEATS = 12


@dataclass
class Lines:
    prices: np.ndarray
    phases: np.ndarray
    vectors: np.ndarray
    gaps: np.ndarray


def calibrate(u, work):
    """Use disjoint residual disks around unit phases, including an evaluation allowance."""
    t, v = schur(u, output="complex")
    w = t.diagonal()/abs(t.diagonal())
    assert np.linalg.norm(u @ v - v*w, axis=0).max() < 1e-12
    np.testing.assert_allclose(v.conj().T @ v, np.eye(len(w)), rtol=0, atol=1e-12)
    p = (v.conj()*(work @ v)).sum(axis=0).real
    order = np.argsort(p)
    w = w[order]
    gaps = np.min(abs(w[:, None]-w)+3*np.eye(len(w)), axis=1)
    assert min(gaps) > 7e-5 and min(gaps[:4]) > .002
    # max sum of electric prices + at most eight active exchanges
    assert np.linalg.norm(work, 2) < 25
    err = 50*np.sqrt(2)*RESIDUAL/(gaps-RESIDUAL) + 1e-9
    assert err[:4].max() < PRICE_ERROR/2
    p = p[order]
    assert np.all(np.diff(p[:5]) > 2*max(err))
    return Lines(p, w, v[:, order], gaps)


def isolate(offset, lines):
    """One signed frequency in each registered filter and a bound on all other terms."""
    ratios = lines.phases[:, None]*lines.phases.conj()
    info = []
    for (i, j), ref in zip(PAIRS, REFERENCES[offset], strict=True):
        chords = abs(ratios-np.exp(1j*ref))
        assert chords[i, j]+2*RESIDUAL < 5.1e-8
        chords[i, j] = 3
        gap = chords.min()-2*RESIDUAL
        # Allow any density of norm at most one, including a pure singlet.
        bound = np.sqrt(420)/2*(2/(WIDTH*gap))**REPEATS
        assert bound < LEAK
        info.append(dict(pair=[i, j], nearest=int(np.floor(gap*1e9)),
                         price=round(float(lines.prices[j]-lines.prices[i])*1e9)))
    return info


def simulator(offset):
    """Obtain all phases of the compressed Collider map without sorting or selecting lines."""
    u = np.eye(c.DIM, dtype=complex)
    for gate in replay.compressed(replay.stored(), offset):
        u = gate @ u
    # Replace the table's rounding by its nearest unitary before long powers.
    try:
        left, s, right = np.linalg.svd(u)
    except np.linalg.LinAlgError:
        # The nearly coincident singular values can defeat divide and conquer.
        # Use QR iteration on the same matrix and retain both residual checks.
        left, s, right = svd(u, lapack_driver="gesvd")
    assert abs(s-1).max() < 1e-11
    t, v = schur(left @ right, output="complex")
    w = t.diagonal()/abs(t.diagonal())
    assert np.linalg.norm(u @ v - v*w, axis=0).max() < 1e-11
    return w, v


def window(angles):
    """Mean phase for twelve independent uniforms, including the zero mode."""
    a = (angles+np.pi) % (2*np.pi)-np.pi
    single = np.exp(.5j*(WIDTH-1)*a) * np.sinc(WIDTH*a/(2*np.pi))/np.sinc(a/(2*np.pi))
    return single**REPEATS


def response(offset, w, v, waits):
    """Average centred charge times the reference phase, keeping all 420 squared terms."""
    start = c.LAYOUTS.index(c.LAUNCH[offset])
    basis = v.reshape(84, 5, -1)[start]
    density = (basis.conj().T @ basis)/5
    angles = np.angle(w[:, None]*w.conj())
    means = []
    for seat, ref in zip(SEATS[offset], REFERENCES[offset], strict=True):
        y = np.repeat(c.LOWER[:, seat].astype(float)-.5, 5)
        detector = v.conj().T @ (v*y[:, None])
        terms = density*detector.T
        weighted = terms*window(angles-ref)
        values = [(weighted*np.exp(1j*n*angles)).sum() for n in waits]
        means.append(values)
    return np.array(means).T
