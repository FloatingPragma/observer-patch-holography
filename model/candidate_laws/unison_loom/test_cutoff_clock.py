"""Check sign choices, interval addresses and a continuous dual likelihood bound."""
import json
import numpy as np
import pytest

from . import cutoff_channels as channels, cutoff_clock as clock, cutoff_replay as replay
from .cutoff_paths import HERE, KEYS, archive, return_clock


def doc(name):
    return json.loads((HERE/('cutoff_'+name+'.json')).read_bytes())


def dual(d,cap,theta):
    # Upper bound the unrestricted continuous simplex by independent boxes
    # with a price per radian. Midpoint error uses the Lipschitz constant.
    grid = np.linspace(0.,cap,257)
    mid = (grid[1:]+grid[:-1])/2
    c = np.where(d['plus'],d['cross'],-d['cross'])
    b = np.where(d['plus'],d['offset'],1.-d['offset'])
    main = np.log(b+(c*np.exp(-1j*d['age']*theta)).real)
    p = (b[:,None]+c.real[:,None]*np.cos(mid)+abs(c.imag[:,None])*np.sin(mid)
         +abs(c[:,None])*grid[1]/2+1.e-7)
    rates = np.r_[0.,np.geomspace(.001,60.,45)]
    cost = np.stack([(np.log(p)-r*grid[:-1]).max(axis=1) for r in rates])
    bound = sum((cost[:,d['origin']==i].sum(1)+rates*cap).min() for i in set(d['origin']))
    return main.sum()-bound


@pytest.mark.parametrize('key',KEYS)
def test_launch_receipts(key):
    y,D,chain = archive(key)
    data = doc('paths')[key]
    W = channels.wider(key)
    replayed = doc('replay')[key]
    hits = replay.targets(data['signed'])
    assert sum(map(len,hits.values()))==replayed['destinations']
    assert {(i,t) for i,t,*_ in replayed['signs']}==set(hits)
    for i,t,s,p in replayed['signs']:
        assert 0<p<1 and s==y[t-1,i]
        assert all(t+D[i,j]==u for j,u in hits[i,t].items())
    for i,t,s,p in replayed['signs'][::157]:
        replay.change(i,t,s,hits[i,t],chain)
    for menu,rows in [(D,data['signed']),(W,doc('channels')['cases'][key]['signed'])]:
        assert len(set(r['origin'] for r in rows))==len(rows)
        for r in rows:
            g = r['checks']
            i,j = r['origin'],r['relay']
            start,end,k = r['start'],r['through'],r['later']
            assert 1<=start<end<=k and k+2*D[i,j]<=len(y)
            assert g[0][1]==[i,start] and g[0][2]==g[1][1] and g[1][1][0]==j
            assert g[1][2]==g[2][1] and g[2][1][0]==i and g[2][2]==g[3][1]
            assert g[3][0]==[i,end] and g[4][0]==[i,k] and g[4][1]==g[5][0]
            assert g[5][0][0]==j and g[5][1][0]==i
            for (a,t),(b,u),miss in g:
                assert 1<=t<=52 and y[t-1,a] and u-t==D[a,b]
                if miss:
                    assert 1<=miss[1]<=len(y) and miss[1]-t<menu[a,miss[0]]
    assert not channels.select(D,np.ones_like(W),np.ones_like(y,bool),len(y))


def test_phase_simplex():
    theta = doc('clock')['theta']
    cap = clock.phase_limit(0)
    bounds = np.zeros(3)
    for key in KEYS:
        d,err = return_clock.read(key,theta)
        assert max(err)<1.e-7
        for j,rows in enumerate([doc('paths')[key]['signed'],doc('channels')['cases'][key]['signed']]):
            selected = clock.select(d,rows)
            b = dual(selected,cap,theta)
            bounds[j] += b
        data = doc('origin')[key]
        if not data:
            assert key==KEYS[-1]
            continue
        s = data['52']
        sel = d[(d['write']<=s['through'])&(d['write']-d['age']>=2)]
        assert len(sel)==s['scores']['all']['n']
        assert s['through']<=s['later'] and 2*s['steps']+2>=s['through']+1
        limit = np.log(3)*np.log1p(s['steps'])/(2*np.pi)
        bounds[2] += dual(sel,limit,theta)
        # Independent max-plus convolution, using a full budget allocation.
        M = clock.phase_cells(sel,limit,True,128)
        M = np.log(np.minimum(1.,np.exp(M)+1.e-7))
        upper = 0.
        for a in set(sel['origin']):
            v = np.full(129,-np.inf)
            v[0] = 0.
            for row in M[sel['origin']==a]:
                z = np.full_like(v,-np.inf)
                for t,w in enumerate(row):
                    z[t:] = np.maximum(z[t:],v[:129-t]+w)
                v = z
            upper += v.max()
        assert abs(s['scores']['all']['lower']-clock.clock_fit.score(sel,theta)+upper)<1.e-5
    print('dual checks',bounds)
    assert np.all(bounds>[220.,104.,25.])
