from hashlib import sha256
from itertools import product
import json

import numpy as np
import pytest

from ..chime import sphere
from . import motion


def local_hand(log):
    """Accumulate local sums directly, as a check on the dense matrix reader."""
    faces = np.array(log['faces'])
    x = np.array(log['initial_loads']) - 1
    labels = (7*x*x-2)/np.sqrt(10)
    degree = np.bincount(faces.ravel())
    u = np.bincount(faces.ravel(), weights=np.repeat(labels, 3))/degree
    a, b = motion.geometry.chart(faces).edges.T
    phase = []
    for t in range(1, log['passes']+1):
        phase.append(np.pi/6 * (1/np.sqrt(1+np.exp(np.sqrt(t)*u[faces]))).mean(axis=1))
        u = (u + np.bincount(a, weights=u[b], minlength=len(u))
             + np.bincount(b, weights=u[a], minlength=len(u))) / (1+degree)
    return np.array(phase).reshape(-1, len(faces))


def test_both_signs_reverse_and_ties():
    for a, b in product(range(3), repeat=2):
        free = (a == 1) != (b == 1)
        hit = 0
        for coin in (0, 1):
            x = (a+b)//2 + ((a+b) % 2)*coin
            y = a+b-x
            words = np.uint8(27*a + 9*b + 3*x + y)
            row = motion.classify(words, 2*motion.TIE)
            assert row['solitary'] == free
            assert row['moved'] == (free and x != a)
            assert row['slow'] == (free and x != 1)
            assert motion.classify(27*b+9*a+3*y+x, -2*motion.TIE) == row
            hit += int(row['slow'])
            for gap in (-motion.TIE, 0., motion.TIE):
                tie = motion.classify(words, gap)
                assert tie['tie'] == free and not tie['slow']
        assert hit == int(free)


def test_phase_has_no_later_inputs():
    folder = motion.HERE/'records'/'L1-2502'
    raw = json.loads((folder/'home.json').read_bytes())
    log = {k: raw[k] for k in ('faces', 'initial_loads')}
    faces = np.array(log['faces'])
    label = (7*(np.array(log['initial_loads'])-1)**2-2)/np.sqrt(10)
    u = np.array([label[(faces == i).any(axis=1)].mean() for i in range(faces.max()+1)])
    first = np.pi/6 * (1/np.sqrt(1+np.exp(u[faces]))).mean(axis=1)
    got = motion.increments(dict(log, passes=3))
    np.testing.assert_allclose(got[0], first, atol=1.e-14, rtol=0)
    np.testing.assert_array_equal(got, motion.increments(dict(log, passes=10))[:3])
    assert motion.increments(dict(log, passes=0)).shape == (0, len(faces))


@pytest.mark.parametrize('key,file,expect', [
    ('records', 'manifest.json', (400, 6469, 12928)),
    ('repeat', 'repeat_manifest.json', (944, 11495, 23285)),
])
def test_manifest_and_opposite_endpoint(key, file, expect):
    # Count on the other endpoint's copy. The main reader verifies both
    # deliveries. This fast cross-check uses the archived appointment slots.
    result = json.loads((motion.HERE/'motion.json').read_bytes())[key]
    raw = (motion.HERE/file).read_bytes()
    entries = json.loads(raw)
    assert result['manifest_sha256'] == sha256(raw).hexdigest()
    assert len(result['trials']) == len(entries) == 8
    for row in result['trials']:
        entry = entries[row['key']]
        assert entry['receipts'] == row['receipts']
        assert entry['writes'] == row['writes']
        assert entry['strict'] == row['totals']['opposite']
        journal = (motion.HERE/key/row['key']/'home.json').read_bytes()
        assert sha256(journal).hexdigest() == entry['files']['home.json']
        log = json.loads(journal)
        phase = local_hand(log)
        np.testing.assert_allclose(motion.increments(log), phase, atol=2.e-14, rtol=0)
        n = len(log['faces'])
        peers = np.array(log['partners'])
        j, slot = np.where(peers < np.arange(n)[:, None])
        i = peers[j, slot]
        codes = sphere._codes(log).reshape(n, row['writes'], 3)[j, :, slot].T
        solo = (codes//27 == 1) ^ (codes//9 % 3 == 1)
        gap = np.abs(phase[:, i]-phase[:, j])
        assert not np.any(solo & (gap > 1.e-13) & (gap < 6.e-10))
        unequal = solo & (gap > motion.TIE)
        endpoint = np.where(codes//3 % 3 == 1, phase[:, i], phase[:, j])
        assert unequal.sum() == row['totals']['unequal']
        assert (unequal & (endpoint == np.minimum(phase[:, i], phase[:, j]))).sum() == row['totals']['slow']
        assert len(j)*row['writes'] == row['totals']['contacts']
    t = result['totals']
    assert (result['writes'], t['slow'], t['unequal']) == expect
    assert t['average_sse'] < t['frozen_sse']
    assert result['hand_test']['interval95'][0] < .5 < result['hand_test']['interval95'][1]
