"""Replay all legal variations by full loads instead of tracing sparse changes."""
import json

import numpy as np
import pytest

from . import consent_order as consent, reader
from .latency import packet
from .remote_trips import KEYS, HERE, Visits


def replay(info,tape,book):
    mesh = reader.layout(info)
    pairs = mesh.pair
    flags = {}
    live = np.zeros((0,book.n),np.uint8)
    origins = np.empty((0,2),int)
    for w,actual in enumerate(book.ends):
        left = info['initial_loads'] if w==0 else book.ends[w-1]
        fresh = np.asarray([book.address(w*book.M+i) for i in range(book.M)
                            if sum(book.raw[w*book.M+i][:2])%2],int).reshape(-1,2)
        stocks = np.vstack([np.tile(np.asarray(left,np.uint8),(len(fresh),1)),live])
        origins = np.vstack([fresh,origins])
        votes = np.tile((tape['lo'][w]>tape['hi'][w]).astype(np.uint8),(len(stocks),1))
        votes[np.arange(len(fresh)),fresh[:,1]] ^= 1
        for edges in mesh.visits:
            i,j = pairs[edges].T
            z = stocks[:,i]+stocks[:,j]
            x = z//2+(z&votes[:,edges])
            stocks[:,i],stocks[:,j] = x,z-x
        continuing = np.logical_and(np.min(stocks,axis=1)==0,np.max(stocks,axis=1)==2)
        changed = continuing!=(w+1<book.T)
        for row in origins[changed]:
            flags[tuple(row)] = w+1
        keep = ~changed&(stocks!=actual).any(axis=1)
        live,origins = stocks[keep],origins[keep]
    return flags


@pytest.mark.parametrize('key',KEYS)
def test_flags(key):
    info,tape,*_ = packet(key)
    book = Visits(key)
    doc = json.loads((HERE/'consent_order.json').read_bytes())
    saved = doc['runs'][key]
    first = replay(info,tape,book)
    assert first==consent.later_flags(book)
    assert len(first)==saved['any_response']
    assert sorted(set(first.values()))==saved['sensitive']
    assert saved['diameter']==23
    for k,v in consent.sensitivity(info,tape,book).items():
        assert v==saved[k]
    # Distinct sites with all forward pairs timelike in the expanding
    # chart, and likewise when physical distances stay fixed in flat space.
    steps = np.exp(-doc['gamma']*np.arange(book.T))
    assert saved['example_diameter']>0
    assert np.min(steps[:-1]-steps[1:])>saved['example_diameter']
    assert doc['gamma']>saved['example_diameter']


def test_compare():
    doc = json.loads((HERE/'consent_order.json').read_bytes())
    actual = consent.run()
    for name in ['positive','either','later','later_either']:
        assert actual[name]==pytest.approx(doc[name],abs=1.e-4)
    for key,s in doc['runs'].items():
        for name in ['remaining','still','witnesses']:
            assert actual['runs'][key][name]==s[name]
