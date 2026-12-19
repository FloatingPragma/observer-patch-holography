"""Check the destination clock against the trigger record and the full disk."""
from itertools import product

import numpy as np

from . import arrival_phase as ap
from .cutoff_paths import archive


def test_receiving_clock():
    rows, tags = ap.observations()
    assert len(rows) == 7425
    for book,key in enumerate(ap.travel.KEYS):
        active, _, _ = archive(key)
        for row, (_, age, start, end, steps) in zip(rows[tags[:,0] == book],
                                                   tags[tags[:,0] == book], strict=True):
            h, t = row['end'], row['write']
            before = np.flatnonzero(active[:t-1,h])
            assert active[t-1,h] and age == (t-before[-1]-1 if len(before) else t)
            assert steps >= int(row['origin'] != h)
    panel = ap.compare(rows, tags)
    assert sum(panel[k]['base']['count'] for k in ('charged','single','lost')) == 7237
    charged = panel['charged']
    assert charged['base']['count'] == 2698 and charged['delayed'] == 342
    assert 10.37 < charged['base']['bound'] < 10.38
    split = charged['by_crossings']
    assert 8.38 < split['bound'] < 8.40
    assert split['bound']-.01*split['drift'] > np.log(200)
    assert panel['lost']['base']['bound'] < 0


def test_disk_bound_without_optimal_fit(monkeypatch):
    x = np.empty(4, [('age',int),('cross',complex),('offset',float),('plus',bool)])
    x['age'] = [1,2,4,8]
    x['cross'] = [.3+.1j, .1-.2j, -.15j, .38-.2j]
    x['offset'] = [.5,.4,.7,.48]
    x['plus'] = True
    tags = np.zeros((len(x),1), int)
    X = np.column_stack((x['cross'].real,x['cross'].imag))
    monkeypatch.setattr(ap,'design',lambda rows:(X,np.array([-.65,.4])))
    # For every possible sign word compute the reported statistic with
    # a deliberately poor reference. Then integrate under the null.
    words = np.array(list(product([False,True],repeat=len(x))))
    values = []
    for case in words:
        x['plus'] = case
        cost = ap.score(x,tags)
        assert cost['cost'] > .01
        values.append(np.exp(cost['bound']))
    for radius in (0.,.5,1.):
        for phi in np.linspace(0, 2*np.pi, 35):
            q = x['offset']+X@(radius*np.array([np.cos(phi),np.sin(phi)]))
            pmf = np.prod(np.where(words,q,1-q),axis=1)
            assert pmf@values <= 1.
    # All rows can now be matched exactly by a common angle.
    x['age'] = [1,13,25,37]
    assert ap.score(x,tags)['used'] == 0


def test_reference_does_not_read_signs():
    rows, tags = ap.sample('L2-9093')
    subset = rows[:60].copy()
    X,w = ap.design(subset)
    subset['plus'] ^= True
    alt,v = ap.design(subset)
    np.testing.assert_array_equal(X,alt)
    np.testing.assert_array_equal(w,v)
    assert np.linalg.norm(w) < 1+1.e-12
