"""Cross-check on the half-field form with the path cosine transform."""

from fractions import Fraction as F

import numpy as np
from scipy.linalg import schur

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import (
    charged_edge as edge, edge_clock as clock, edge_split as split,
)


def cosine_step(m):
    n = 4*m+1
    k = np.arange(n)*np.pi/n
    c = np.sqrt(2/n)*np.cos(np.outer(k, np.arange(n)+.5))
    c[0] /= np.sqrt(2)
    free = c.T@np.diag(np.exp(-1j*(1-np.cos(k))/3))@c
    half = np.diag(np.exp(-1j*np.array(edge.costs(m))/72))
    return half@free@half


def test_separated_angle_and_opposite_placement():
    for m in range(1, 17):
        lo, hi = split.certificate(m)
        assert isinstance(hi, F)
        if m >= 3:
            assert hi < F(1, 5000)
        angles = np.sort(-np.angle(np.linalg.eigvals(cosine_step(m))))
        assert lo < angles[0] < hi and 1/36 < angles[1] < angles[-1] < 1
        if m >= 2:
            assert edge.certificate(m)[1] < lo


def test_blind_counter_and_simultaneous_control():
    t, u = schur(cosine_step(11), output="complex")
    w = t.diagonal()
    waits = (1-w**4096)/(4096*(1-w))
    delays = np.r_[0, 1 << np.arange(14)]
    predicted = (w**delays[:, None])@(abs(u[0])**2*waits**2)
    z = split.scores(11)
    np.testing.assert_allclose(z, predicted, rtol=0, atol=1e-10)
    report = split.run()
    lo, hi = report["phase"]
    assert .00015 < lo < min(-np.angle(w)) < hi < .00016
    assert 1.28 < -np.angle(z[-1]/z[0]) < 1.29
    control = clock.spectrum(11)
    assert abs(np.angle(control[14]/control[0])) < 2e-6
