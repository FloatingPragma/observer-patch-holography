"""A matching fixed by the six-edge rings, before the comparison draws."""
import json

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
from scipy.special import ndtr

from ..chime import sphere
from ..unison_dwell.read import receive
from .law import HERE, BOOKINGS
from .reader import layout, replay, S
from .score import WINDOW
from .rim import threshold, panel
from .tick import measure, compare


def schedule(info):
    mesh = layout(info)
    (corners,edges,_), = [v for v in mesh.rings if v[1].shape[1]==6]
    tasks = []
    for ring in edges:
        homes = np.unique(mesh.pair[ring])
        legs = np.isin(mesh.pair,homes).sum(axis=1)
        gate = np.flatnonzero(legs==1)
        if len(gate)!=6 or not np.array_equal(np.flatnonzero(legs==2),np.sort(ring)):
            raise ValueError('unexpected incidence')
        tasks.extend([gate,np.sort(ring),np.sort(ring)])
    graph = csr_matrix((np.ones(6*len(tasks)), np.array(tasks).ravel(),
                        np.arange(len(tasks)+1)*6), shape=(len(tasks),len(mesh.pair)))
    if graph.sum(axis=0).max()>6:
        raise ValueError('no uniform matching proof')
    solution = maximum_bipartite_matching(graph,perm_type='column')
    if np.any(solution<0) or len(np.unique(solution))!=len(tasks):
        raise ValueError('reused seam')
    out = []
    for f,ring,(gate,bits,extra) in zip(corners,edges,solution.reshape(-1,3),strict=True):
        i,j = mesh.pair[gate]
        a,b = (i,j) if i in mesh.pair[ring] else (j,i)
        slot = info['partners'][a].index(b)
        out.append((f,a,b,slot,gate,bits,extra))
    return np.array(out)


def sample(key):
    info,tape,signs,receipts = receive(HERE/'records'/key)
    if receipts != json.loads((HERE/'manifest.json').read_text())[key]['receipts']:
        raise ValueError('different delivery')
    f,a,b,slot,gate,ac,bd = schedule(info).T
    words = sphere._codes(info).reshape(len(signs.T),info['passes'],3).astype(int)
    delta = (tape['lo']-tape['hi'])[:WINDOW]/2
    forecast = replay(info,dict(lo=delta, hi=-delta),signs!=0,stop=WINDOW)
    data, intensity = [], []
    for t in range(len(delta)):
        code = words[a,t,slot]
        charge = code//27+code//9%3-2
        odd = abs(charge)==1
        prev = tape['close'][t-1] if t else np.zeros_like(delta[t])
        one = np.where(a<b,tape['lo'][t,gate],tape['hi'][t,gate])
        x = charge*(one-prev[gate])*np.sqrt(S/(6 if t else 2))
        yes = code//3%3!=1
        if np.any(yes[odd]!=(charge*np.sign(b-a)*delta[t,gate]>0)[odd]):
            raise ValueError('comparator and transfer disagree')
        eps = ((tape['lo'][t]+tape['hi'][t])/2-prev)*np.sqrt(S/(2 if t else 1))
        bits = 2*(eps[ac]>0)+(eps[bd]>0)
        u = 2*ndtr(abs(eps[ac]))-1
        raw = tape['rate'][t,f,2:]
        h = np.exp(-S*(raw*raw).sum(axis=1)/2)
        flag = u<threshold(yes,h)
        means = forecast['loop'][t,f,2:]
        v = 1-(means*means).sum(axis=1)/4
        intensity.extend(measure(raw[odd & yes]))
        data.extend(np.column_stack([np.full(len(f),t+1),ac,a,b,bd,f,x,yes,v,h,u,bits,flag])[odd])
    return dict(events=data, intensity=intensity)


def clock(group):
    # The order here is for a detector check. It is not a home clock.
    Q = np.array([x for d in group for x in d['intensity']])
    heights = np.array([1-e[8] for d in group for e in d['events'] if e[7]])
    return compare(Q, heights)


def run():
    data = {f'L{l}-{s}':sample(f'L{l}-{s}') for l,s in BOOKINGS}
    book = json.loads((HERE/'manifest.json').read_text())
    omit = max(data,key=lambda k:book[k]['writes'])
    result = dict(counts={k:len(d['events']) for k,d in data.items()},omit=omit)
    for name,l in [('L1',1),('L2',2),('shorter',2)]:
        group = [d for k,d in data.items() if k.startswith(f'L{l}-')
                 and (name!='shorter' or k!=omit)]
        result[name] = panel(group)
        result[name]['admitted_counter'] = clock(group)
    return result


if __name__=='__main__':
    out = run()
    (HERE/'aperture.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    for k in ('L1','L2','shorter'):
        print(k,out[k])
