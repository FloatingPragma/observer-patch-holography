"""Independent controls on the directional response and comparisons across epochs."""
import numpy as np
import pytest
from scipy.stats import chi2

from ..unison_loom import carrier
from . import spread as s, spread_time as st
from .test_thermal import compare, MANIFEST, saved


@pytest.fixture(scope='module')
def entries():
    return s.collect()


def test_saved_and_transfers(entries):
    result = st.report(entries)
    compare(result, saved('spread_time'))
    assert [row['count'] for row in result['histories'].values()] == [16, 19, 22, 8]
    panels = [p for _, p, _ in entries.values()]
    held = s.combine(panels[2:])
    assert len(held.y) == 148714
    steady = result['held']['arc']['0.0']['fit']
    baseline = result['held']['none']['0.0']['fit']
    a, b, w, scale = steady
    ref = a/(1+np.exp((b+scale*held.arc-held.lag)/w))
    u, v, width, _ = baseline
    alt = u/(1+np.exp((v-held.lag)/width))
    score = result['held']['none']['0.0']
    assert ((held.y-alt)**2-(held.y-ref)**2).sum() == pytest.approx(score['extra'])
    pulls = np.zeros((held.meter.max()+1, 4))
    np.add.at(pulls, held.meter, (alt-ref)[:, None]*held.axis)
    assert score['se'] == pytest.approx(np.sqrt(12)*np.linalg.norm(pulls))
    for g in st.GRID[1:]:
        fit = result['held']['chord'][str(g)]['fit']
        t, k = held.lag, held.k
        a, b, w, scale = fit
        curve = (1-g*scale*held.chord*np.exp(g*(k-8))).clip(min=0.)
        # Invert the exponential travel budget in a different order.
        power = np.zeros_like(curve)
        valid = curve > 0
        power[valid] = curve[valid]**(1/(g*w))*np.exp((t[valid]-b)/w)
        trial = a*power/(1+power)
        np.testing.assert_allclose(trial, st.curve(fit, g, t, k, held.chord)[0], atol=1.e-12)


def test_analysers(entries):
    # A label reversal flips the signed component even below resolution.
    p = next(iter(entries.values()))[1]
    assert np.max(abs(s.dot(p.axis, p.cross))) < 1.e-10
    a = p.axis[:100]
    b = p.cross[:100]
    for strength in [0., 1.e-8, .04]:
        x, y = b+strength*a, b-strength*a
        left, side = s.axes(x, y, 0)
        right, _ = s.axes(y, x, 1)
        np.testing.assert_allclose(left, -right, atol=1.e-12)
        assert np.max(abs(s.dot(left, b))) < 1.e-10
        assert np.max(abs(s.dot(side, x))) <= 1.e-7


def test_rank_and_noise(entries):
    for key, (events, p, rank) in entries.items():
        info, tape, _ = s.round_trip.receive(key, MANIFEST[key]['receipts'])
        C, _ = carrier.oriented(info)
        V = s.unit(carrier.spatial(C)[0])
        # Reconstruct columns by direct centering at each date, then sum
        # all repeated observations into a single linear map on raw reports.
        weights = np.zeros((s.END, len(V), 4, 9))
        sample = []
        for i, (_, e, _) in enumerate(events):
            source = s.unit(V[C[e] != 0].sum(0))
            keep = np.flatnonzero((p.launch == i) & (p.lag >= 16) & (p.lag < 36))
            sample.extend([source]*len(keep))
            for t in np.unique(p.lag[keep]):
                ix = keep[p.lag[keep] == t]
                date, dest = divmod(p.meter[ix], len(V))
                assert set(dest) == set(np.flatnonzero(C[e] == 0))
                v = V[dest]-np.mean(V[dest], axis=0)
                weights[date, dest] += np.einsum('nc,i,nj->ncij', p.axis[ix], source, v).reshape(-1, 4, 9)
        W = weights.reshape(-1, 9)
        S = np.array(sample)
        # Cholesky whitening may differ by a rotation. Singular values and
        # the largest noise eigenvalue must agree anyway.
        inv = np.linalg.inv(np.linalg.cholesky(S.T@S/len(S)))
        W = W@np.kron(inv.T, np.eye(3))/len(S)
        y = tape['rate'][:s.END].ravel()
        M = (y@W[:len(y)]).reshape(3, 3)
        sv = np.linalg.svd(M, compute_uv=False)
        np.testing.assert_allclose(sv, rank['main']['singular'], atol=1.e-11)
        sd = np.sqrt(3)*np.linalg.svd(W, compute_uv=False)[0]
        assert sd == pytest.approx(rank['main']['sd'])
        assert rank['main']['tail'] == pytest.approx(chi2.sf((sv[-1]/sd)**2, 3), rel=1.e-9, abs=1.e-24)
        assert rank['side']['tail'] > .5


def test_faster_rates(entries):
    for ruler in st.RULERS:
        for g in st.GRID[1:]:
            count = 0
            for _, p, _ in entries.values():
                d = getattr(p, ruler)
                for i, j, w in st.pairs(p, ruler, g):
                    assert np.all(w > 0)
                    np.testing.assert_array_equal(p.lag[i], p.lag[j])
                    assert np.all(d[i] > d[j])
                    assert np.all(g*(p.k[j]-p.k[i]) > 0)
                    for factor in (1., 3.):
                        expanded = (d[j]/d[i])*np.exp(g*factor*(p.k[j]-p.k[i]))
                        assert np.all(expanded > 1.)
                    count += len(w)
            assert (count == 0) == (ruler == 'steps' and abs(g) == .0025)
