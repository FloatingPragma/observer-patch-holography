"""Audit the local source using both histories and direct contact records."""
from collections import Counter
from fractions import Fraction
from itertools import combinations

import numpy as np
import pytest

from . import phase_choice, polarity_hands as ph, polarity_region


def test_distinguish_two_histories():
    R = polarity_region.Region('L2-6093')
    d, h = R.d, 4
    words = np.tile(d.offers[1], (2,1))
    words[1,[85,89,235,418,433,434]] ^= True
    stock, j = phase_choice.allocate(d.mesh, d.stock[1], words)
    assert np.all((stock.min(1) == 0) & (stock.max(1) == 2))
    shell, edges, c, joint = ph.support(R,h)
    np.testing.assert_array_equal(j[0,edges]@c, j[1,edges]@c)
    assert np.any(j[0,edges] != j[1,edges])
    masks = []
    for gain in j:
        flags = np.zeros(d.mesh.n,bool)
        flags[d.mesh.pair[gain != 0].ravel()] = True
        assert joint[tuple(flags[shell]), tuple(gain[edges])] > 0
        masks.append(flags)
    changed = masks[0] != masks[1]
    assert not changed[R.near[h]].any()
    assert shell[changed[shell]].tolist() == [6,75]
    np.testing.assert_array_equal(masks[0], ph.archive(d.key)[0][1] != 0)
    item = ph.listener(R,h,masks[0])
    assert [item['cases'][k]['alternatives'] for k in ('prior','mask','loops','both')] == [36,2,3,1]
    assert item['query'] == [193] and item['replies'] == [0]
    # Withhold the answer before building the joint law and requesting
    # seam 193. Only the final held-out comparison may detect this edit.
    d.gains[1,85] = 9
    assert ph.support(R,h)[-1] == joint
    with pytest.raises(AssertionError, match='withheld gains'):
        ph.listener(R,h,masks[0])


def test_marginal_and_withheld_coordinates():
    R = polarity_region.Region('L2-6093')
    for h in (4, 17, 200):
        k, edges, law = R.count(h)
        more, _, _ = R.count(h, include_second_shell=True)
        _, coordinates, c, joint = ph.support(R,h)
        assert coordinates.tolist() == edges
        plain = ph.collapse(joint,c)
        assert plain[(),()] == Counter({v:w*2**(more-k) for v,w in law.items()})
        masks = ph.collapse(joint,c,flags=True)
        both = ph.collapse(joint,c,flags=True,circulation=True)
        assert ph.spread(both) <= ph.spread(masks) <= ph.spread(plain)
        for group in masks.values():
            take = ph.queries(group)
            for x in group:
                observed = {i:x[i] for i in take}
                assert ph.recover(group, observed, take) == x
            if take:
                for alt in combinations(range(len(edges)), len(take)-1):
                    assert len({tuple(x[i] for i in alt) for x in group}) < len(group)
                with pytest.raises(ValueError):
                    ph.recover(group, {}, ())


def test_weighted_spread_and_remaining_tie():
    group = {0:Counter({(1,0):3, (0,1):1}), 1:Counter({(0,0):4})}
    assert ph.spread(group) == Fraction(1,64)
    panel = ph.settlement('L2-9093')
    assert panel['homes'] == 75
    assert panel['ambiguous'] == dict(prior=70, mask=47, loops=10, both=1)
    assert panel['queries'] == {0:28, 1:31, 2:11, 3:5}
    assert panel['examples'][0]['home'] == 68
    assert abs(panel['electric']-1.591528) < 1.e-6
