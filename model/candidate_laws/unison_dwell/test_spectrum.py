"""External checks on proper phase, projected likelihood and record integrity."""
import json
from pathlib import Path

import numpy as np

from ..chime import sphere
from ..unison import candidate
from ..unison.round_screen import geometry, law
from . import lift, read, spectrum
from .action import Action
from .curvature import Conformal, stability
from .reserve import Reserve

HERE = Path(__file__).parent


def test_split_motion_is_exact_continuous_free_rotation():
    w = np.array([.15, .76, 1.22])
    for delta in (.12, .25, .33):
        f = -w*np.tan(delta*w/2)
        step = np.sin(delta*w)/w
        np.testing.assert_allclose(1+f*step, np.cos(delta*w))
        np.testing.assert_allclose(2*f+step*f*f, -w*np.sin(delta*w))


def test_projected_innovations_match_independent_scalar_filters():
    rng = np.random.default_rng(83)
    chart = geometry.chart(sphere.sphere(1))
    g, pin = read.matrices(chart)
    q = g.shape[1]
    k, v = np.linalg.eigh(g.T@g+pin*np.eye(q))
    v = v[:, :9]
    r, j = rng.normal(size=(2, 18, q))
    share = rng.uniform(.5, 1., size=len(r))
    projected = []
    def record(err, cov):
        projected.append(spectrum.finite_score(err@v, v.T@cov@v))
    read.likelihood(r, j, g, pin, np.broadcast_to(share[:, None], r.shape),
                    chart.edges, action=True, curvature=True, project=record)
    result = spectrum.wave(r@v, j@v, k[:9], chart.radius, share, 'finite')
    np.testing.assert_allclose(result[:, 0], projected, atol=2e-12, rtol=2e-12)


def test_future_does_not_change_past_and_basis_rotation_is_invisible():
    rng = np.random.default_rng(18)
    r,j = rng.normal(size=(2, 10, 9))
    k = np.repeat([.4, .8, 1.4], [1, 3, 5])
    args = k, 2., np.linspace(1., .7, 10), 'round', spectrum.GAPS
    out = spectrum.wave(r,j,*args)
    rot, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    r[:, 1:4] = r[:, 1:4]@rot
    j[:, 1:4] = j[:, 1:4]@rot
    np.testing.assert_allclose(spectrum.wave(r,j,*args), out, atol=1e-12)
    r[6:] += 7
    np.testing.assert_allclose(spectrum.wave(r,j,*args)[:6], out[:6], atol=1e-12)


def test_dipole_and_quadrupole():
    c = geometry.chart(sphere.sphere(2))
    d = .75+.1*c.xyz[:, 1]
    fit, rms, lower = lift.dipole(c, d[None, :])
    np.testing.assert_allclose(fit[0], d)
    assert rms[0]<1e-13 and np.isclose(lower[0], .65)
    d += .05*(3*c.xyz[:, 1]**2-1)
    assert lift.dipole(c, d[None, :])[1][0] > .02


def test_archive_and_constituent_hypotheses():
    r = json.loads((HERE/'spectrum.json').read_text())
    assert len(r['rows']) == 8
    assert r['selected'] == 0
    assert np.flatnonzero(np.array(r['total']['L2']['full']['gap_gain']) >= -np.log(20)).tolist() == list(range(5))
    trial = json.loads((HERE/'curvature.json').read_text())
    big = [x for x in trial if x['curved'] and x['key'].startswith('L2')]
    assert sum(x['negative'] for x in big) == 340
    assert sum(x['witness'] for x in big) == 335
    assert all(x['witness']<=x['negative'] for x in trial)


def test_arc_default_and_disabled_controls():
    original = candidate.simulate(0, 1801, meter=law.Arc())
    for cls in (Action, Conformal, Reserve):
        meter = cls(False)
        _, readings, book = candidate.simulate(0, 1801, meter=meter, lab=meter,
                                                drift_share=meter.share)
        for k, values in original[1].items():
            np.testing.assert_array_equal(readings[k], values)
        n = len(readings['rate'])
        np.testing.assert_array_equal(book['hand'][:n], original[2]['hand'][:n])
