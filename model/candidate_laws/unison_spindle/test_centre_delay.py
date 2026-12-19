"""Independent score, reversal, interpolation and common-noise checks."""
import numpy as np
import pytest
from scipy.special import erf

from . import two_centres as tc, common_read as common, centre_delay as delay, fractional
from .test_local_triple import alternate
from .test_thermal import MANIFEST, compare, saved


@pytest.fixture(scope='module')
def runs():
    return tc.collect()


def test_archive_and_masks(runs):
    compare(common.report(runs), saved('common_read'))
    for key, r in runs.items():
        info, t, _ = tc.round_trip.receive(key, MANIFEST[key]['receipts'])
        z = (t['lo'][0]-t['hi'][0])/np.sqrt(12)
        sign, mag = tc.encoded(z)
        np.testing.assert_array_equal(mag >= tc.HALF, erf(abs(z)/np.sqrt(2)) >= .5)
        assert len(r['bits']) == 36
        for ix, ring in enumerate(r['design']['rings']):
            base, b = tc.word(mag, ring)
            new = mag.copy()
            new[ring] ^= tc.HALF
            masked, other = tc.word(new, ring)
            np.testing.assert_array_equal(base, masked)
            assert other+b == 1 and b == r['bits'][ix]
            np.testing.assert_array_equal(np.sign(tc.opening(sign, new)), sign)
        for h, home in enumerate(tc.HOMES):
            np.testing.assert_array_equal(r['y'][h], t['rate'][:tc.T, info['faces'][home]].reshape(tc.T, -1))
        scores = np.sum((r['pair']-r['y'])**2, axis=(3, 4))
        np.testing.assert_array_equal(scores.argmin(axis=1), np.tile(r['bits'][:, None], (1, 2)))
        # Orienting an axis by the answer is only for scoring.
        np.testing.assert_allclose(tc.analyser(r['pair'])*(2*r['bits']-1)[:, None, None, None], r['u'])
        assert np.max(abs(tc.spread.dot(r['pair'].mean(1), r['u']))) < 1.e-9


def test_displacement(runs):
    one, two = delay.split(runs)
    train, test = delay.areas(one, tc.T), delay.areas(two, tc.T)
    vector, _, pred, _ = delay.fit(train, test, 'vector')
    L = np.linalg.cholesky(train['cov'])
    x = np.linalg.solve(L, train['points'][:, :4])
    z = np.linalg.solve(L, train['y'])
    np.testing.assert_allclose(np.linalg.lstsq(x, z, rcond=None)[0], vector)
    shifts = pred/train['gain']
    for q, (r, mask) in enumerate(two):
        d = shifts[q*25:q*25+25]
        residual, _, cov = delay.repeat(r, mask, d, tc.T, 4)
        assert np.linalg.eigvalsh(cov).min() > -1.e-10
        out = []
        for v, lag in zip(r['x'][mask], d, strict=True):
            first, second = v if lag >= 0 else v[::-1]
            relabel = np.arange(tc.T)-abs(lag)
            direct = second-np.interp(relabel, np.arange(-1, tc.T), np.r_[0., first])
            out.extend(direct.reshape(4, 11).sum(axis=1))
        np.testing.assert_allclose(out, residual, atol=1.e-10)
        # Rebuild every coefficient by direct interpolation of the unit
        # pulses. Check the retained dimensions without inverting a Gram matrix.
        H = np.zeros((len(d), 4, 2, tc.T, 12))
        for i, (axis, lag) in enumerate(zip(r['u'][mask], d, strict=True)):
            late = int(lag >= 0)
            for a in range(tc.T):
                block = a//11
                H[i, block, late, a] += axis[late, a]
                for b in range(tc.T):
                    H[i, block, 1-late, b] -= max(0., 1-abs(a-b-abs(lag)))*axis[1-late, b]
        H = H.reshape(len(residual), -1)
        np.testing.assert_allclose(H@r['y'].ravel(), residual, atol=1.e-10)
        np.testing.assert_allclose(3*H@H.T, cov, atol=1.e-10)
        sv = np.linalg.svd(np.sqrt(3)*H, compute_uv=False)
        assert (sv > .001).sum() == (sv > .1).sum() == 95


def test_gain_intervals(runs):
    result = saved('common_read')['history']
    for key, r in runs.items():
        diff = r['pair'][:, 0]-r['pair'][:, 1]
        sources = r['design']['sources'].tolist()
        witness = result[key]['reversal']
        at = .1
        for interval in witness['cover']:
            assert interval['lo'] == at
            at = interval['hi']
            for ratio in [interval['lo'], at]:
                smallest = np.inf
                for j, (a, b) in enumerate(interval['labels']):
                    for k, s in enumerate(interval['sources']):
                        arm = diff[sources.index(s)]
                        x, y = np.linalg.norm(arm[0, :a])**2/6, np.linalg.norm(arm[1, :b])**2/6
                        smallest = min(smallest, (-1)**(j+k)*(x-ratio*y)/(1+ratio))
                assert smallest >= interval['margin']-1.e-8
            assert interval['margin'] >= .05
        assert at == 10.
        info, tape, _ = tc.round_trip.receive(key, MANIFEST[key]['receipts'])
        mesh, gains, z = tc.assignments(info, tape['lo']-tape['hi'])
        sign, mag = tc.encoded(z)
        true = alternate(info, mesh, gains, z)
        for source in {v['source'] for v in witness['equal']}:
            i = sources.index(source)
            other = mag.copy()
            other[r['design']['rings'][i]] ^= tc.HALF
            alt = alternate(info, mesh, gains, tc.opening(sign, other))
            b = r['bits'][i]
            np.testing.assert_allclose(true, r['pair'][i, b], atol=2.e-5, rtol=0.)
            np.testing.assert_allclose(alt, r['pair'][i, 1-b], atol=2.e-5, rtol=0.)
        for v in witness['equal']:
            i = sources.index(v['source'])
            a, b = v['writes']
            data = (r['y']-r['pair'][i])**2
            own, alt = data if not r['bits'][i] else data[::-1]
            e = (alt-own)/6
            assert e[0, :a].sum()-e[1, :b].sum() == pytest.approx(v['measured'])


def test_common_statistics(runs):
    train_set, test_set = delay.split(runs)
    train = delay.areas(train_set, tc.T)
    beta = delay.fit(train, train, 'vector')[0]/train['gain']
    for r, pick in test_set:
        fit = delay.design(r)[:, :4]@beta
        times = np.arange(tc.T)
        for i in np.flatnonzero(pick):
            schedules = common.schedules(r, i, fit[i])
            for clock in ['expanding', 'contracting']:
                np.testing.assert_array_equal(common.slots(*schedules['round']), common.slots(*schedules[clock]))
            pair = r['pair'][i]
            m = (pair[1]-pair[0])/np.sqrt(12)
            for name, (offset, rate) in schedules.items():
                pairs = common.slots(offset, rate)
                optical = times if rate == 0 else -np.expm1(-times*rate)/rate
                actual = optical[pairs[:, 1]]-optical[pairs[:, 0]]
                assert np.max(abs(actual-offset)) <= .503
                assert np.all(np.diff(pairs, axis=0) > 0)
                if name not in ('fitted', 'reversed', 'round'):
                    continue
                q, full, odds = common.matched(pair, r['y'], pairs)
                increment = np.diff(q, prepend=0.)/2
                for h in range(2):
                    P = common.extract(m[h], pairs[:, h], increment)
                    np.testing.assert_allclose(P@P.T, np.eye(len(P)), atol=1.e-11)
                    np.testing.assert_allclose(P@m[h].ravel(), np.sqrt(increment), atol=2.e-7)
                    for step, cut in enumerate(pairs[:, h]):
                        assert not np.any(P[step, 12*(cut+1):])
                        left = np.linalg.norm(m[0, :pairs[step, 0]+1])**2
                        right = np.linalg.norm(m[1, :pairs[step, 1]+1])**2
                        assert q[step] == pytest.approx(2*min(left, right))
                    values = P@r['y'][h].ravel()/np.sqrt(3)
                    means = pair[:, h].reshape(2, -1)@P.T/np.sqrt(3)
                    loss = np.sum((values-means)**2, axis=1)
                    assert odds[h] == pytest.approx((loss[0]-loss[1])/2, abs=5.e-6)


def test_insufficient_budget():
    with pytest.raises(ValueError, match='impossible'):
        common.extract(np.zeros((1, 12)), [0], [1.])


def test_fractional_clocks(runs):
    """Rebuild the statistic from scalar interpolation and individual meter uses."""
    out = fractional.report(runs)
    compare(out, saved('fractional'))
    for rate, result in zip(fractional.RATES, out, strict=True):
        for (r, mask), group in zip(delay.split(runs)[1], result['groups'], strict=True):
            stamps = np.arange(tc.T)
            light = stamps if rate == 0 else -np.expm1(-rate*stamps)/rate
            coeff = np.zeros_like(r['y'])
            measured = 0.
            count = 0
            for i, row in zip(np.flatnonzero(mask), group['rows'], strict=True):
                early = tc.HOMES.index(row['early'])
                late = 1-early
                arm = r['design']['round_shift'][i]
                assert (late-early)*arm >= 0
                t = stamps[row['first_late']-1:]
                count += len(t)
                target = light[t]-abs(arm)
                assert np.all(target >= 0)
                x = target if not rate else -np.log1p(-rate*target)/rate
                steady = t-abs(arm)
                assert np.max(abs(x-steady)) == pytest.approx(row['drift'], abs=1.e-12)
                values = r['x'][i]
                y = values[late, t]-np.interp(x, stamps, values[early])
                m = r['mu'][i]
                q = m[late, t]-np.interp(x, stamps, m[early])
                measured += y@q
                assert q@q == pytest.approx(row['response'])
                for j, z, val in zip(t, x, q, strict=True):
                    coeff[late, j] += val*r['u'][i, late, j]
                    k = int(z)
                    coeff[early, k] -= val*(k+1-z)*r['u'][i, early, k]
                    coeff[early, k+1] -= val*(z-k)*r['u'][i, early, k+1]
                if rate == fractional.H:
                    # No interval boundary is crossed on the expanding grid.
                    # One alternating scalar projection attains the norm bound.
                    np.testing.assert_array_equal(x.astype(int), steady.astype(int))
                    d = r['pair'][i, 1, early]-r['pair'][i, 0, early]
                    f = (-1.)**stamps*np.linalg.norm(d, axis=1)/np.sqrt(12)
                    D = np.linalg.norm(np.interp(x, stamps, f)-np.interp(steady, stamps, f))
                    assert D == pytest.approx(row['bound'], abs=1.e-11)
                    assert (1+erf(D/np.sqrt(8)))/2 == pytest.approx(row['best'])
            assert count == group['terms']
            assert measured == pytest.approx(group['observed'])
            assert np.sum(coeff*r['y']) == pytest.approx(measured)
            assert 3*np.linalg.norm(coeff)**2 == pytest.approx(group['variance'])
            pair = r['pair'][-1, r['bits'][-1]]
            assert np.sum(coeff*pair) == pytest.approx(sum(q['response'] for q in group['rows']))
            error = r['y']-pair
            view = np.stack((error[..., 1::2], -error[..., ::2]), axis=-1)
            assert np.sum(view.reshape(error.shape)*coeff) == pytest.approx(group['rotated'])
        assert result['terms'] == 1878
        assert result['best'] < .555
