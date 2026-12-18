"""Do broadcast decisions supply the comparisons missing from the active root order?"""
import json
from math import exp, log, pi

import numpy as np
from scipy.sparse.csgraph import shortest_path

from ..chime import sphere
from ..unison.candidate import appointments
from . import moving_hand as mh, order_rate, return_clock
from .latency import packet
from .remote_trips import HERE, KEYS, Visits


def sensitivity(info,tape,book):
    neighbors = np.array(info['neighbors'])
    graph = np.zeros((book.n,book.n),bool)
    graph[np.arange(book.n)[:,None],neighbors] = True
    distances = shortest_path(graph,unweighted=True).astype(int)
    diameter = int(distances.max())
    visits,pairs,ids,*_ = appointments(info)
    layers = sphere._layers(pairs,visits,True)
    flags = info['stop_flags']
    tests = 0
    changes = []
    for w,actual in enumerate(book.ends):
        # All one-winner variations batched in parallel. The first row
        # is always unmodified. Keep the signs even at originally even gates.
        options = np.array([h for h in range(book.M)
                            if sum(book.raw[w*book.M+h][:2])%2],int)
        e = np.array(book.edge)[options]
        tests += len(e)
        votes = np.tile(tape['lo'][w]>tape['hi'][w],(len(e)+1,1))
        votes[np.arange(1,len(e)+1),e] ^= True
        x = info['initial_loads'] if w==0 else book.ends[w-1]
        stock = np.tile(np.array(x,np.uint8),(len(votes),1))
        for ix,a,b,*_ in layers:
            total = stock[:,a]+stock[:,b]
            left = (total+votes[:,ids[ix]])//2
            stock[:,a],stock[:,b] = left,total-left
        if not np.array_equal(stock[0],actual):
            raise ValueError('different principal history')
        decision = (stock==0).any(axis=1).astype(int)+2*(stock==2).any(axis=1)
        if decision[0]!=flags[w+1] or sphere._consent(stock[0],neighbors.T,diameter)!=flags[w+1]:
            raise ValueError('wrong consensus')
        for i in np.flatnonzero(decision!=flags[w+1]):
            if sphere._consent(stock[i],neighbors.T,diameter)!=decision[i]:
                raise ValueError('wrong changed consensus')
            a,b = book.pair[options[i-1]]
            changes.append(dict(write=w+1,seam=int(e[i-1]),ends=[int(a),int(b)],
                                observed=int(decision[0]),alternative=int(decision[i]),
                                hops_to_zero=int(min(distances[0,a],distances[0,b]))))
    return dict(diameter=diameter,tests=tests,changes=sorted(changes,key=lambda y:(y['write'],y['seam'])))


def later_flags(book):
    """First differing stop for each possible flipped odd winner, all later signs fixed."""
    first = {}
    for h,(u,v,x,y,_) in enumerate(book.raw):
        if (u+v)%2==0:
            continue
        a,b = book.pair[h%book.M]
        delta = {a:y-x,b:x-y}
        gates = book.next[h].copy()
        prev = h
        while delta:
            k = min(gates.values())
            t = prev//book.M
            if k//book.M!=t and book.continuing(t,delta)!=(t+1<book.T):
                first[tuple(book.address(h))] = t+1
                break
            if k==len(book.raw):
                break
            a,b = book.pair[k%book.M]
            l,r,m,n,win = book.raw[k]
            total = l+r+delta.pop(a,0)+delta.pop(b,0)
            new = (total+win)//2
            for site,change in [(a,new-m),(b,total-new-n)]:
                gates.pop(site,None)
                if change:
                    delta[site] = change
                    gates[site] = book.next[k][site]
            prev = k
    return first


def eligible(d,dist,T,extra_orders):
    # P in the original interval, with no universal passage between
    # any two of the three labels. Give every sensitive step full reach.
    i,j,b = d['write']-d['age'],d['write'],d['origin']
    lo = np.maximum(1,j-dist[0,b]+3)
    hi = i+dist[b,0]-3
    k = np.arange(1,T+1)
    group = np.cumsum(np.isin(np.arange(T+1),extra_orders))
    allowed = (k>=lo[:,None])&(k<=hi[:,None])
    same = (group[k]==group[i,None])&(group[k]==group[j,None])
    return (allowed&same).any(axis=1)


def run():
    theta = json.loads((HERE/'modular_clock.json').read_bytes())['L1']['best']['phase']
    gamma = 2*pi*theta/log(3)
    result = {}
    pool,extended = [],[]
    for key in KEYS:
        info,tape,*_ = packet(key)
        visits = Visits(key)
        report = sensitivity(info,tape,visits)
        times = sorted(set(x['write'] for x in report['changes']))
        dist = order_rate.delays(info,visits,True)
        data = return_clock.read(key,theta)[0]
        selected,_,_ = mh.intervals(data,dist,visits.T,2)
        d = data[selected&(data['age']>=2)]
        keep = eligible(d,dist,visits.T,times)
        if eligible(d,dist,visits.T,range(1,visits.T+1)).any():
            raise ValueError('full reach leaves an incomparable pair')
        pool.append(d[keep])
        first = later_flags(visits)
        observed = sorted(k for k,v in first.items() if k[0]==v)
        if observed!=[(row['write'],row['seam']) for row in report['changes']]:
            raise ValueError('direct replay')
        later = sorted(set(first.values()))
        extra = eligible(d,dist,visits.T,later)
        extended.append(d[extra])
        report.update(any_response=len(first),sensitive=later,still=int(extra.sum()),
                      witnesses=[[*min(k for k,v in first.items() if v==w),w] for w in later])
        # Normalize remaining conformal time at version 1 to one.
        last_gap = exp(-(visits.T-2)*gamma)*(1-exp(-gamma))
        example = last_gap/2
        if not 0<example<last_gap:
            raise ValueError('lost the strict scale')
        result[key] = dict(**report,labels=times,T=visits.T,long=len(d),remaining=int(keep.sum()),
                           last_gap=last_gap,example_diameter=example)
    d = np.concatenate(pool)
    x = np.concatenate(extended)
    return dict(runs=result,gamma=gamma,later=mh.assess(x,theta,arc=mh.TIGHT),
                later_either=mh.assess(x,theta,True,mh.TIGHT),positive=mh.assess(d,theta,arc=mh.TIGHT),
                either=mh.assess(d,theta,True,mh.TIGHT))


if __name__=='__main__':
    doc = run()
    (HERE/'consent_order.json').write_text(json.dumps(doc,indent=2,allow_nan=False)+'\n')
    for k,v in doc['runs'].items():
        print(k,v['tests'],v['diameter'],len(v['changes']),v['labels'],
              v['long'],v['remaining'],v['example_diameter'])
    print(doc['positive'],doc['either'])
