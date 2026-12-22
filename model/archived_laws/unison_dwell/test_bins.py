"""Endpoint, reversal and measured decision checks for the finite alphabet."""
import json
from pathlib import Path

import numpy as np

from . import bins
from .law import busy


def test_rate_cuts_and_tails():
    cuts = np.array([-bins.LIMIT, bins.LOW, 0., bins.HIGH, bins.LIMIT])
    near = np.vstack((np.nextafter(cuts,-np.inf), cuts, np.nextafter(cuts,np.inf)))
    codes = bins.encode(near, True)
    assert codes.min()==0 and codes.max()==2*bins.OFFSET+3 < 2**34
    np.testing.assert_array_equal(busy(bins.restore(codes,True)),
                                  ((near<=bins.LOW)|(near>=bins.HIGH)).astype(int))
    np.testing.assert_array_equal(bins.restore(bins.encode(near))>0, near>=0)
    np.testing.assert_array_equal(bins.encode(bins.restore(codes,True),True), codes)
    near_six = np.array([np.nextafter(np.sqrt(6.),0.),np.sqrt(6.),np.nextafter(np.sqrt(6.),np.inf)])
    for sign in [-1,1]:
        assert list(busy(sign*near_six)) == [0,0,1]
        assert list(busy(bins.restore(bins.encode(sign*near_six,True),True))) == [0,0,1]
    # A single ordinary cell, with no split, can lose the decision.
    assert bins.encode(near[0,3]) == bins.encode(near[2,3])
    assert codes[0,3] != codes[2,3]


def test_archive_footprint():
    result = json.loads(Path(bins.__file__).with_suffix('.json').read_text())
    assert result['totals']['tails']==0
    assert result['totals']['samples']==470700
    assert result['totals']['signs']==117240
    assert result['totals']['decisions']==39660
    for r in result['runs']:
        assert sum(row['samples'] for row in r['detail'].values())==3*(r['signs']+r['decisions'])
    row = bins.trial(Path(bins.__file__).parent/'records'/result['runs'][0]['key'])
    assert row['detail']==result['runs'][0]['detail']
    assert abs(row['rounded_gain_nats']-result['runs'][0]['rounded_gain_nats'])<1.e-10
