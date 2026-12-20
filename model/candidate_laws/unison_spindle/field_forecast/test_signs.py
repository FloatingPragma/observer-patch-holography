"""Calibrate the exclusion zone on a separate booking and test the sign statistic."""

import json

import numpy as np
import pytest

from ...unison_loom import reader
from .. import clock_trial as trial
from . import meters, panel, signs


@pytest.fixture(scope='module')
def archive():
    base = trial.ROOTS['spindle']
    key = 'L2-7093'
    entry = json.loads((base/'manifest.json').read_bytes())[key]
    info, tape, h = trial.read(base, key, entry)
    return info, tape, h, meters.Chart.from_report(info)


def test_openings(archive):
    info, tape, _, _ = archive
    z, even = signs.first(info, tape)
    assert even.any() and not even.all()
    with pytest.raises(ValueError):
        signs.first(info, dict(tape, lab=np.ones(1)))
    with pytest.raises(ValueError):
        signs.first(info, dict(tape, hi=tape['lo']))
    assert len(panel.KEYS) == len(set(panel.KEYS)) == 384
    assert panel.KEYS[0] == 'L2-2274093'
    assert panel.KEYS[-1] == 'L2-2657093'
    assert z.shape == (480,)


@pytest.mark.parametrize('d,counts', [(1, (66, 164, 73)), (2, (38, 92, 47)), (3, (22, 91, 28))])
def test_separated_reversal_on_replica(archive, d, counts):
    # This is an independent check of locality. No replay value enters either score.
    info, tape, h, chart = archive
    layout = signs.Design.from_chart(chart, d)
    r, s, j = layout.corners, layout.sources, layout.edges
    assert (len(r), len(s), len(j)) == counts
    c = chart.turn
    assert np.all(abs(c[r][:, j]).sum(axis=0) == 2)
    seen = set(r)
    for _ in range(d):
        links = (c[list(seen)] != 0).any(axis=0)
        assert not links[s].any()
        seen.update(np.flatnonzero((c[:, links] != 0).any(axis=1)))
    assert np.all((c[list(seen)][:, s] != 0).any(axis=0))

    z, even = signs.first(info, tape)
    changed = {k: v.copy() for k, v in tape.items()}
    at = s[even[s]]
    changed['lo'][0, at] = tape['hi'][0, at]
    changed['hi'][0, at] = tape['lo'][0, at]
    z2, even2 = signs.first(info, changed)
    np.testing.assert_array_equal(even, even2)
    np.testing.assert_array_equal(z2[at], -z[at])
    original = reader.replay(info, tape, h, stop=d+1)
    other = reader.replay(info, changed, h, stop=d+1)
    for key, columns in [('loop', r), ('electric', j)]:
        diff = (original[key]-other[key])[:, columns]
        assert not diff[:d].any()
        assert abs(diff[d]).max() > 1.e-9

    # Compare against a literal sum over all receiving times and locations.
    contributions = layout.contributions(z, even, tape)
    a, b = signs.WEIGHTS[d]
    u = layout.kernel@(np.sin(z[s])*even[s])
    pred = layout.response.T@u
    g = (2*tape['rate'][:, r, 1]-3*tape['rate'][:, r, 3])/5
    x = tape['close'][:, j].copy()
    for t in range(11):
        x[t] = .5*x[t]+.25*(tape['lo'][t+1, j]+tape['hi'][t+1, j])
    expected = [sum(a[t]*(g[t]@u) for t in range(12)),
                sum(b[t]*(x[t]@pred) for t in range(12)), g[d-1]@u, x[d-1]@pred]
    np.testing.assert_allclose(contributions.sum(axis=1), expected, atol=1.e-12)
    assert not contributions[:, ~even[s]].any()


def test_bounds():
    assert signs.bound_signs(np.zeros(8), False)['bound'] is None
    assert signs.bound_signs(-np.ones(32), False)['bound'] == 1
    assert signs.bound_signs(-np.ones(32), True)['bound'] == pytest.approx(2*np.exp(-16))
    assert signs.bound_signs(np.ones(32), False)['bound'] < signs.ALPHA
