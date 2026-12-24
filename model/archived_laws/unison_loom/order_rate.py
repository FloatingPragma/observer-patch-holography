"""Bound the change of the conformal interval using two missing and two present comparisons."""
from functools import lru_cache
from math import exp,expm1,log,pi

import json
import numpy as np
from scipy.optimize import brentq
from scipy.sparse.csgraph import shortest_path

from . import journal_range, clock_fit as cf, delivery_rate as rate, return_clock
from .latency import packet
from .remote_trips import KEYS, HERE, Visits


def delays(info,book,contacts):
    # One-hop imports from the previous version. Optionally include
    # within-write ordering and an import from every shared loop holder.
    direct = np.zeros((book.n,book.n),bool)
    for i,peers in enumerate(info['neighbors']):
        direct[i,peers] = True
    if contacts:
        parent = np.eye(book.n,dtype=bool)
        for i,j in book.pair:
            parent[i] = parent[j] = parent[i]|parent[j]
        direct |= parent.T
        inc = np.zeros((book.n,np.max(info['faces'])+1),int)
        inc[np.arange(book.n)[:,None],info['faces']] = 1
        direct |= inc@inc.T>0
    np.fill_diagonal(direct,False)
    return shortest_path(direct,directed=True,unweighted=True).astype(int)


def ratio(h,t,d,loss):
    # Eliminate the distance. Normalize by the conformal duration of one cycle.
    a = d-2-2*loss
    if h==0:
        return a/d
    return (-expm1(-h*a))/(-expm1(-h*d))*exp(h*(t-d-1))


@lru_cache(None)
def limit(t,d,loss):
    if t<=d+1 or d<=2+2*loss:
        raise ValueError('empty time comparison')
    return brentq(lambda h:ratio(h,t,d,loss)-1,0.,10/(t-d-1),xtol=1.e-15)


def pick(dist,t,loss):
    rows = []
    for i in range(len(dist)):
        l,r = dist[i],dist[:,i]
        d = l+r
        allow = np.flatnonzero((np.minimum(l,r)>=2+loss)&(d+1<t))
        if not len(allow):
            continue
        j = min(allow,key=lambda b:(limit(t,int(d[b]),loss),b))
        a,b = int(l[j]),int(r[j])
        rows.append(dict(sender=i,relay=int(j),outward=a,inward=b,
                  early=[1,a-loss,a+b-1-2*loss],late=[t-a-b,t-b,t],
                  limit=limit(t,a+b,loss)))
    return rows


def records(key):
    info,tape,signs,*_ = packet(key)
    digest = json.loads((HERE/'manifest.json').read_bytes())[key]['receipts'][0]['active_sha256']
    journal_range.active_chain(info,tape,signs,digest)
    book = Visits(key)
    rev = Visits(key,True)
    result = {}
    for name,mode in [('parents',False),('contacts',True)]:
        dist = delays(info,book,mode)
        if not np.array_equal(dist,delays(info,rev,mode)):
            raise ValueError('order changed')
        for loss in [0,1,2]:
            rows = pick(dist,book.T,loss)
            if not rows:
                raise ValueError('no pair')
            result[name+str(loss)] = dict(n=len(rows),weakest=max(x['limit'] for x in rows),
                tightest=min(x['limit'] for x in rows),rows=rows)
    return result


def profiles(data,theta):
    return {int(h):rate.curve(data[data['origin']==h],theta) for h in np.unique(data['origin'])}


def compare(order,signs,theta):
    by_home = {k:profiles(d,theta) for k,d in signs.items()}
    result = {}
    for name in order[KEYS[0]]:
        owners = []
        obs = []
        for key,p in order.items():
            local = []
            for row in p[name]['rows']:
                i = row['sender']
                if i in by_home[key]:
                    obs.append((by_home[key][i],row['limit']*log(3)/(2*pi)))
                    owners.append(key)
                    local.append(i)
            if len(local)!=len(by_home[key]):
                raise ValueError('missing sender')
        result[name] = dict(homes=len(obs),total=rate.joint(obs),
            omit_longest=rate.joint([r for k,r in zip(owners,obs,strict=True) if k!='L2-6093']))
    return dict(count=sum(map(len,signs.values())),panels=result)


def run():
    order = {key:records(key) for key in KEYS}
    theta = json.loads((HERE/'modular_clock.json').read_bytes())['L1']['best']['phase']
    manifest = json.loads((HERE/'manifest.json').read_bytes())
    full = {k:return_clock.read(k,theta)[0] for k in KEYS}
    local = {k:cf.observations(k,manifest,independent=True,stop=52) for k in KEYS}
    results = dict(all_signs=compare(order,full,theta),no_links=compare(order,local,theta))
    for p in order.values():
        for row in p.values():
            row['zero'] = row['rows'][0]
            row['shapes'] = sorted(set((v['outward'],v['inward']) for v in row.pop('rows')))
    pooled = cf.fit(np.concatenate(list(full.values())),reference=theta)
    return dict(order=order,signals=results,common_phase=pooled['outer_radians'])


if __name__=='__main__':
    doc = run()
    (HERE/'order_rate.json').write_text(json.dumps(doc,indent=2,allow_nan=False)+'\n')
    for k,v in doc['order'].items():
        print(k,[(label,r['zero']['outward'],r['zero']['inward'],round(r['weakest'],6)) for label,r in v.items()])
    print(doc['common_phase'])
    for k,x in doc['signals'].items():
        print(k,x['count'],[(label,round(p['total']['log_e'],3),p['total']['upper']) for label,p in x['panels'].items()])
