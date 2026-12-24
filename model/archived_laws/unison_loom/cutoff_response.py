"""Check optical distances against the independent loop reports and composed routes."""
import json
import numpy as np
from scipy.sparse.csgraph import shortest_path

from . import (cutoff_atlas as atlas, cutoff_channels as channels, cutoff_clock as clock,
               phase_brightness as light, phase_copies as copies, phase_radius as radius)
from .cutoff_paths import HERE, KEYS, archive, return_clock
from .phase_records import read


def routes(d, extra=False, reverse=False):
    contact = np.eye(d.mesh.n, dtype=bool)
    visits = channels.order_rate.Visits(d.key,reverse)
    for a,b in visits.pair:
        contact[a] = contact[b] = contact[a] | contact[b]
    owner,_ = copies.holders(d.mesh)
    share = owner.T @ owner
    step = contact.T @ share
    if extra:
        step = share @ step
    return np.maximum(1,shortest_path(step,directed=True,unweighted=True).astype(int))


def compare(d, y, D, W, opposite, theta):
    signs = channels.select(D,W,y[:return_clock.STOP]!=0,len(y))
    data = return_clock.read(d.key,theta)[0]
    selected = clock.select(data,signs)
    i = np.arange(len(D))
    levels = W[i,opposite]
    return dict(windows=len(signs),maximum=int(W.max()),min_opposite=int(min(levels)),
                short=i[levels<3].tolist(),signed=signs),selected


def span(x, D, W, stop):
    # Relative to the frozen chart, for every launch with the requisite labels.
    # The limiting misses and hits occur at opposite ends of the run.
    dist = np.linalg.norm(x[:,None]-x,axis=-1)
    i,j = np.nonzero(D)
    def bound(q,k,hit):
        when = stop-k if (q<1000)==hit else 1
        return float(atlas.budget(q,when,k))
    out = {}
    for q in atlas.RATES:
        high,low = [[bound(q,k,h) for k in range(int(D.max())+1)] for h in (True,False)]
        lo = np.array(low)[W[i,j]-1]/dist[i,j]
        hi = np.array(high)[D[i,j]]/dist[i,j]
        z = int(np.argmax(lo))
        out[str(q)] = dict(lower=float(lo[z]),upper=float(hi.min()),pair=[int(i[z]),int(j[z])],
                           miss=int(W[i[z],j[z]]-1))
    return out


def meters(d, x, W, composed):
    owner,_ = copies.holders(d.mesh)
    pair = d.mesh.pair
    end = x[pair]
    # A favourable choice of source endpoint, even separately per holder.
    def distance(y):
        return np.linalg.norm(end[:,:,None]-y,axis=-1).min(1)
    length = distance(x)
    centre = distance((owner@x)/owner.sum(1)[:,None])
    far = np.stack([np.where(h,length,-1.).argmax(1) for h in owner],axis=1)
    nearest = np.stack([length[:,h].min(1) for h in owner],axis=1)
    worst = length[np.arange(len(end))[:,None],far]
    count = bad = 0
    records = {}
    for (e,f),changes in radius.responses(d).items():
        ids = np.flatnonzero(owner[f])
        if np.any(composed[pair[e]][:,ids].min(0)>1):
            raise ValueError('missing composed transfer')
        count += 1
        if W[pair[e]][:,ids].min(0).max()>1:
            bad += 1
        for t,n in changes:
            # One choice per actual report, selected without looking at the traces.
            score = (float(worst[e,f]),-e)
            if (t,f) not in records or score>records[t,f][0]:
                records[t,f] = score,dict(write=t,seam=e,sources=pair[e].tolist(),corner=f,
                        change=n,holder=int(far[e,f]),far=score[0],near=float(nearest[e,f]),
                        centre=float(centre[e,f]))
    rows = [records[k][1] for k in sorted(records)]
    return dict(minimum=float(worst.min()),possible=len(end)*len(owner),
                active=count,outside=bad,rows=rows)


def measure(d, rows, rates, periods, placement):
    # All three proposed clocks. At most two periods ending at the close of t+1.
    # The opening of t is the close of t-1. The first admitted t is 2.
    selected = []
    for r in rows:
        t = r['write']
        b = max(float(atlas.budget(int(q),t+1-periods,periods))/k for q,k in rates.items())
        if r[placement]>b+1.e-6:
            selected.append(dict(first=[t,r['change']],corner=r['corner']))
    return light.observed(d,selected,'first')


def run():
    doc = json.loads((HERE/'cutoff_atlas.json').read_bytes())
    x = np.array(doc['sites'])/doc['unit']
    opposite = np.array(json.loads((HERE/'cutoff_dimension.json').read_bytes())['certificate']['opposite'])
    theta = json.loads((HERE/'modular_clock.json').read_bytes())['L1']['best']['phase']
    parts = {k:{} for k in ('composed','extra')}
    out = dict(histories={})
    panels = {}
    for key in KEYS:
        d = read(key)
        y,D,_ = archive(key)
        W = channels.wider(key)
        comp = routes(d)
        stats = {}
        for k in parts:
            R = comp if k=='composed' else routes(d,True)
            if not np.array_equal(R,routes(d,k=='extra',True)) or (R>W).any():
                raise ValueError('unexpected interleaving or missing path')
            rec,parts[k][key] = compare(d,y,D,R,opposite,theta)
            rec['scale'] = span(x,D,R,len(y))
            stats[k] = rec
            print(key,k,rec['windows'],rec['min_opposite'],len(rec['short']),flush=True)
        data = meters(d,x,W,comp)
        stats['meters'] = data
        stats['parallel'] = span(x,D,W,len(y))
        row = {}
        for tag in ['frozen','parallel','composed']:
            scales = stats['parallel'] if tag=='parallel' else stats['composed']['scale']
            rates = {q:1. if tag=='frozen' else u['lower'] for q,u in scales.items()}
            for p,place in [(1,'far'),(2,'far'),(2,'centre'),(2,'near')]:
                name = f'{tag}-{p}-{place}'
                obs = measure(d,data['rows'],rates,p,place)
                row[name] = len(obs)
                panels.setdefault(name,[]).extend(obs)
        stats['counts'] = row
        out['histories'][key] = stats
        print(data['active'],data['outside'],len(data['rows']),data['minimum'],row,flush=True)
    out['meter_bounds'] = {k:light.bound(rows) for k,rows in panels.items() if rows}
    for k,v in out['meter_bounds'].items():
        print(k,v['unique'],v['lower_count'],v['prob_zero'])
    for k,q in parts.items():
        out[k] = {name:clock.scores(data,theta) for name,data in [
            ('all',q),('zero',{i:u[u['origin']==0] for i,u in q.items()}),
            ('unmoved',{i:u[u['stay']] for i,u in q.items()})]}
        print(k,out[k]['all']['n'],out[k]['all']['lower'])
    return out


if __name__=='__main__':
    doc = run()
    (HERE/'cutoff_response.json').write_text(json.dumps(doc,separators=(',',':'),allow_nan=False)
                                             .replace('},{','},\n{')+'\n')
