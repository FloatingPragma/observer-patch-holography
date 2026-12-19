"""Cross-check raw contact gains without using spatial singular coordinates."""
import json
from pathlib import Path

import numpy as np
import pytest

from ...chime import ports, sphere
from ...unison_loom import balance, reader
from .. import clock
from . import bands, carrier, drive, impulse, matched, response


def test_matched_windows():
    with pytest.raises(ValueError):
        matched.thirds(2)
    for count in range(3, 354):
        pieces = [np.arange(count)[w] for w in matched.thirds(count).values()]
        kept = np.concatenate(pieces)
        assert all(len(p) == count//3 for p in pieces)
        assert kept[0] == 0 and kept[-1] == count-1
        assert np.all(np.diff(kept) > 0)


@pytest.mark.parametrize('single', [False, True])
def test_raw_direction_and_transfer(single):
    rng = np.random.default_rng(413)
    n = 11
    matrix = rng.normal(size=(8, 4))
    matrix[:, -1] = -matrix[:, :-1].sum(axis=1)
    singular = matched.basis(matrix)
    loop = rng.normal(size=(n, 4))
    flux = rng.normal(size=(n, 8))
    flux[2] = 0.
    gain = rng.uniform(.5, 1.5, (n, 1)) if single else .83
    initial = rng.normal(size=8)
    steps = gain*flux-1.11*loop@matrix.T
    states = np.vstack([initial, initial+steps.cumsum(axis=0)])
    opening, closing = states[:-1].copy(), states[1:].copy()
    x, y, s, f = matched.pairs(opening, closing, loop, flux, singular, single)
    np.testing.assert_allclose(matched.remove(y-1.11*s*x, f), 0., atol=1.e-12)
    if not single:
        num, den = matched.transfer(y, f, len(singular[1]))
        assert num/den == pytest.approx(gain)

    opening += rng.normal(size=opening.shape)
    closing += rng.normal(size=closing.shape)
    x, y, s, f = matched.pairs(opening, closing, loop, flux, singular, single)
    num, var = matched.contrast(x, y, s, f)
    if single:
        electric = opening-closing
        factor = np.full(n, np.sqrt(.5))
    else:
        q, scale = matched.differences(n)
        d = np.diff(np.eye(n+1), axis=0)
        repeats = np.diag([1.]+[.5]*(n-1)+[1.])
        whiten = scale*q@d
        np.testing.assert_allclose(whiten@repeats@whiten.T, np.eye(n), atol=1.e-12)
        joined = np.vstack([opening[0], (closing[:-1]+opening[1:])/2, closing[-1]])
        electric = -q@d@joined
        flux = q@flux
        loop = q@loop
        factor = scale.ravel()
    for b in (0., .83, 1., 1.11, 2.):
        top = bottom = 0.
        for e, j, m, scale in zip(electric, flux, loop, factor, strict=True):
            obs = e*np.sqrt(balance.S)*scale
            field = m*np.sqrt(balance.S/balance.ALPHA)
            a = matrix*(np.sqrt(balance.ALPHA)*scale)
            normal = np.eye(len(m))+a.T@a
            t = field+b*a.T@obs
            direction = a@np.linalg.solve(normal@normal, t)
            if j@j > 0.:
                direction -= j*(j@direction)/(j@j)
            top += direction@(obs-b*a@field)
            bottom += direction@direction+b*b*np.sum((direction@a)**2)
        assert impulse.score(num, var, b) == pytest.approx(top/np.sqrt(bottom), abs=1.e-10)


def test_all_contact_receipt():
    r = json.loads(Path(matched.__file__).with_suffix('.json').read_bytes())
    assert r['limit'] == impulse.LIMIT
    for name, count, size in [('paired', 48, 1209), ('additional', 24, 691)]:
        row = r[name]
        assert row['preparations'] == count and row['each'] == size
        assert row['reports'] == 3*size+row['omitted']
        assert 0 < row['omitted'] <= 2*count
        assert set(row['tests']) == {'first', 'middle', 'last'}
        for window in row['tests'].values():
            assert set(window) == {'single', 'combined', 'transfer'}
            for method, reading in window.items():
                assert abs(reading['at_one']) < r['limit']
                (lo, hi), = reading['intervals']
                assert 0. < lo < 1 < hi
                if method != 'transfer':
                    assert reading['zero'] > r['limit']


def test_transport_windows_include_exact_boundary_resets():
    # A full 39-report archive fits the independent chronological reader.
    records = bands.archived()
    next(records)
    _, info, tape = next(records)
    mesh = reader.layout(info)
    code = sphere._codes(info).reshape(mesh.n, -1, 3).astype(int)
    fired = (code//3 % 3 != code//27).any(axis=2).T
    contrast = tape['lo']-tape['hi']
    phases = np.sqrt(reader.S)*contrast[0]/2
    link = reader.pulses(ports.H[mesh.port], phases)
    electric = np.zeros_like(link)
    settings = []
    for flux in drive.current(info, mesh):
        settings.append([[e, *link[e].ravel().view(float)] for e in np.flatnonzero(flux)])
        _, grad = reader.loops_and_gradient(mesh, link)
        electric += flux[:, None, None]*reader.Y-reader.H*grad
        link = link@reader.drift(electric)
    ref = clock.design(info, contrast, fired.astype(int))
    rows, error = carrier.compile_rows(info, tape, fired, settings)
    assert error < 1.e-10
    for name, window in matched.thirds(len(fired)).items():
        result, (moved, outside, older) = rows[name]
        expected = ref[(~ref['stay']) & (ref['write']-ref['age'] >= window.start)
                       & (ref['write'] <= window.stop)]
        assert len(result) == moved-outside-older
        assert np.any(expected['write']-expected['age'] == window.start)
        for key in ('age', 'receiver', 'write'):
            np.testing.assert_array_equal(result[key], expected[key])
        for key in ('poly', 'high'):
            np.testing.assert_allclose(result[key], expected[key], atol=1.e-11, rtol=0.)
    with pytest.raises(ValueError):
        carrier.compile_rows(info, tape, fired, settings[:-1])


def test_transported_phase_receipt():
    r = json.loads(Path(carrier.__file__).with_suffix('.json').read_bytes())
    for name, group in r.items():
        assert group['early_error'] < 1.e-7
        assert group['ten_percent']['free'] < np.log(1000) < group['ten_percent']['fixed']
        for row in group['tests'].values():
            expected = row['moved']-row['outside']-row['older']
            for arm in (['spindle', 'loom'] if name == 'paired' else ['spindle']):
                result = row[arm]
                assert result['count'] == expected
                assert result['against_nominal'] < np.log(1000)
                assert any(a < clock.LOW < b for a, b in result['fixed'])
                freed = result['free']
                x = clock.LOW if arm == 'spindle' else 0.
                assert any(a <= x <= b for a, b in freed['angles'])
                assert (freed['log_against_stop'] > np.log(1000)) == (arm == 'spindle')


def test_sinusoidal_likelihood_peak_and_wrapping():
    # The phases align at the same angle, including a peak across the cut.
    k = np.array([1, 3, 10, 48])
    a = np.array([.56, .5, .25, .6])
    c = np.array([.34, .5, .18, .2])
    for y in (0., .712345, 2*np.pi-1.e-7):
        lo, hi = response.peak(a, c*np.exp(1j*k*y), k)
        assert lo <= np.log(a+c).sum() <= hi
        assert hi-lo < .001


def test_last_rate_bounds_with_free_second_angle():
    r = json.loads(Path(carrier.__file__).with_suffix('.json').read_bytes())
    for rate in ('0.9', '1.0', '1.1'):
        together = np.zeros(2)
        for group in r.values():
            row = group['rates'][rate]
            lo, hi = row['common']
            assert 0. <= hi-lo <= .001
            assert row['by_age'][1] < lo
            together += row['common']
        assert (together[0] > np.log(1000)) == (rate == '1.1')
        if rate == '0.9':
            assert together[1] < np.log(1000)
