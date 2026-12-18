"""Compare sender and reflector hand readings on actual returned discrepancies."""
import json

import numpy as np

from ..chime import ports, sphere
from . import clock_fit as cf, connection as cn, reader
from .latency import packet
from .law import HERE, BOOKINGS
from .load_signal import Visits, four

STOP = 52


def independent(key,theta):
    """Track resets by endpoint, using the spectral link update and direct phases."""
    info,tape,signs,j,*_ = packet(key)
    mesh = cn.Mesh(info)
    addr = reader.layout(info)
    z = (tape['lo']-tape['hi'])/np.sqrt(12)
    n = addr.n
    hand = np.tile(reader.RESET,(n,1))
    E = np.zeros((len(addr.pair),5,5),complex)
    words = sphere._codes(info).reshape(n,-1,3).astype(int)
    out = []
    for k in range(min(STOP,len(z))):
        c = np.expm1(1j*z[k])[:,None,None]
        turns = np.eye(5)+c*ports.P[addr.port]+c.conj()*ports.Q[addr.port]
        if k==0:
            U = turns
        hand[:,3:] *= np.exp(-1j*theta)
        code = words[addr.pair[:,0],k,addr.slot[:,0]]
        swap = (j[k]!=0)&((code//27+code//9%3)%2==1)
        for edges in addr.visits:
            a,b = addr.pair[edges].T
            v,w = turns[edges],U[edges]
            f = v@hand[a,:,None]
            g = cn.adj(v)@hand[b,:,None]
            take = swap[edges,None,None]
            hand[a] = np.where(take,cn.adj(w)@g,f)[:,:,0]
            hand[b] = np.where(take,w@f,g)[:,:,0]
        ask = np.flatnonzero(signs[k])
        out.extend(abs(hand[ask,0]+np.where(ask%2,-1j,1)*hand[ask,3])**2/2)
        hand[ask] = reader.RESET
        U,E = mesh.step(U,E,j[k])
    return np.array(out)


def read(key,theta):
    d = cf.observations(key,json.loads((HERE/'manifest.json').read_bytes()),stop=STOP)
    other = independent(key,theta)
    err = abs(other-cf.plus(d,d['age']*theta))
    return d,[float(max(err[d['write']<=k])) for k in (24,STOP)]


def find(d,event):
    (s,_),(u,_),(v,_),(t,_) = event['moves']
    a,_,c,_,_ = event['path']
    receipts = []
    for origin,first,last in [(a,s,t),(c,u,v)]:
        take = np.flatnonzero((d['origin']==origin)&(first<d['write'])&(d['write']<=last))
        if not len(take) or d['write'][take[-1]]!=last:
            raise ValueError('missing reset')
        ages = np.diff(np.r_[first,d['write'][take]])
        if not np.array_equal(ages,d['age'][take]):
            raise ValueError('broken span')
        receipts.append(take.tolist())
    return receipts


def measure(d,theta):
    phase = d['age']*theta
    q = cf.score(d,theta)
    more = cf.plus(d,phase+theta)
    return dict(n=len(d),cycles=int(sum(d['age'])),plus=int(d['plus'].sum()),
                vs_zero=q-cf.score(d,0.),vs_extra=float(q-np.log(np.where(d['plus'],more,1-more)).sum()),
                rate=cf.fit(d,reference=theta)['outer_radians'])


def interval(left,right,theta):
    """Outer interval for two sender increments less one reflector increment."""
    # Bound the product probability throughout each phase box. An L1 point
    # forecast is normalized and fixed independently of these signs.
    limit = cf.score(left,theta)+cf.score(right,theta)+np.log(.05)-1.e-8
    _,a = cf.curve(left,cf.GRID)
    _,b = cf.curve(right,cf.GRID)
    a,b = (np.r_[v,v[0]] for v in (a,b))
    slope = np.arange(len(a))*cf.DT
    lo,hi = np.maximum(0.,slope-cf.DT/2),np.minimum(2*np.pi,slope+cf.DT/2)
    lower,upper = np.inf,-np.inf
    for i in np.flatnonzero(a+max(b)>=limit):
        ok = np.flatnonzero(a[i]+b>=limit)
        lower = min(lower,2*lo[i]-hi[ok[-1]])
        upper = max(upper,2*hi[i]-lo[ok[0]])
    return dict(n=[len(left),len(right)],radians=[float(lower),float(upper)],
                modular=[float(lower/np.log(3)),float(upper/np.log(3))])


def bounds(d,panels,paths,key,sets):
    # Do not treat one phase as two clock readings.
    for i,(a,b) in enumerate([('sender','reflector'),('reflector','sender')]):
        chosen = panels[a]-panels[b]
        sets['spans'][i].append(d[sorted(chosen)])
        emit = 0 if i==0 else 2
        homes = {r['path'][emit] for r in paths}-{r['path'][2-emit] for r in paths}
        sets['stationary'][i].append(d[np.isin(d['origin'],list(homes))])
        if key=='L2-8093':
            sets['two_homes'][i].append(d[d['origin']==168+i])


def run():
    theta = json.loads((HERE/'modular_clock.json').read_bytes())['L1']['best']['phase']
    results = {}
    sets = {k:[[],[]] for k in ('spans','stationary','two_homes')}
    groups = {name:[] for name in ['sender','reflector','either','repeat','prefix24','other']}
    for l,seed in BOOKINGS:
        if l!=2:
            continue
        key = f'L{l}-{seed}'
        d,error = read(key,theta)
        if max(error)>1.e-5:
            raise ValueError('transport precision')
        log = Visits(key)
        paths = [r for r in log.scan()[1] if four(r) and r['contact'][0]<=STOP]
        panel = {name:set() for name in ('sender','reflector','repeat')}
        detail = []
        for event in paths:
            pair = find(d,event)
            for name,take in zip(('sender','reflector'),pair,strict=True):
                panel[name].update(take)
            if key=='L2-8093' and event['path'][:3]==[168,171,169]:
                panel['repeat'].update(pair[0]+pair[1])
            if event['sender']==0 or (key=='L2-8093' and event['path'][:3]==[168,171,169]):
                marks = []
                for k in pair[0]+pair[1]:
                    row = d[k]
                    marks.append(dict(origin=int(row['origin']),end=int(row['end']),write=int(row['write']),
                        age=int(row['age']),sign=1 if row['plus'] else -1,
                        prob_plus=float(cf.plus(row,row['age']*theta))))
                detail.append(dict(launch=event['launch'],marks=marks))
        bounds(d,panel,paths,key,sets)
        panel['either'] = panel['sender']|panel['reflector']
        panel['prefix24'] = {k for k in panel['either'] if d['write'][k]<=24}
        panel['other'] = set(range(len(d)))-panel['either']
        for name,take in panel.items():
            groups[name].append(d[sorted(take)])
        results[key] = dict(deviations=error,trips=len(paths),covered=len(panel['either']),detail=detail)
    free = {k:interval(np.concatenate(a),np.concatenate(b),theta) for k,(a,b) in sets.items()}
    return dict(phase=theta,results=results,free=free,tests={k:measure(np.concatenate(v),theta) for k,v in groups.items()})


if __name__=='__main__':
    table = run()
    (HERE/'return_clock.json').write_text(json.dumps(table,indent=2,allow_nan=False)+'\n')
    print(table['free'])
    for key,data in table['results'].items():
        print(key,data)
    for key,data in table['tests'].items():
        print(key,data)
