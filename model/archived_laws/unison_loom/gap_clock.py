"""Three matched intervals of measured Loom hands. Inspect no sign during selection."""
from hashlib import sha256
import json

import numpy as np

from .relativistic_clock import HERE, cf, distances, journal_range, receive

HASH = 'e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902'


def identify(rows,dist):
    # Only reset and trigger addresses. Each hand has a unique origin and age.
    index = {(int(z['origin']),int(z['write']-z['age']),int(z['age'])):i for i,z in enumerate(rows)}
    if len(index)!=len(rows):
        raise ValueError('ambiguous clock')
    found = []
    for (a,s,g),i in index.items():
        if s<1:
            continue
        for b,d in enumerate(dist[a].astype(int).tolist()):
            if d==0:
                continue
            j = index.get((b,s+d,g))
            k = index.get((a,s+2*d,g))
            if j is not None and k is not None:
                found.append((s,a,b,g,d,i,j,k))
    found.sort(key=lambda t:(-t[3]*t[4],-t[4],*t[:3]))
    keep = []
    used = set()
    for item in found:
        if not used.intersection(item[5:]):
            used.update(item[5:])
            keep.append(item)
    return np.array(found,int),np.array(keep,int)


def contrast(rows,p,q):
    # Log likelihood of p over q and expected log ratio if p applies.
    hit = rows['plus']
    if np.any((p<=0)|(p>=1)|(q<=0)|(q>=1)):
        raise ArithmeticError('unresolved probability')
    a,b = np.log(p/q),np.log((1-p)/(1-q))
    return dict(n=int(hit.size),gain=float(np.where(hit,a,b).sum()),
                expected=float((p*a+(1-p)*b).sum()),
                sd=float(np.linalg.norm((a-b)*np.sqrt(p*(1-p)))))


def calibrate(rows,theta):
    p = cf.plus(rows,theta*rows['age'])
    return {str(f):contrast(rows,p,cf.plus(rows,f*theta*rows['age'])) for f in [0.,.5,2.]}


def read(key,book,theta):
    info,tape,signs,rc = receive(HERE/'records'/key)
    if rc!=book[key]['receipts'] or rc[0]['active_sha256']!=rc[1]['active_sha256']:
        raise ValueError('different active commitments')
    journal_range.active_chain(info,tape,signs,rc[0]['active_sha256'])
    rows = cf.observations(key,book)
    D = distances(info['neighbors'])
    # The selection routine cannot access the outcomes.
    all_rows,kept = identify(rows[['origin','age','write']].copy(),D)
    ids = np.unique(all_rows[:,5:])
    def entry(i):
        x = rows[i]
        return [int(x[k]) for k in ('origin','write','age','end','plus','stay')]
    renumber = {x:j for j,x in enumerate(ids)}
    def encode(t):
        return [renumber[x] for x in t[5:]]
    data = dict(active=rc[0]['active_sha256'],signs=[entry(i) for i in ids],
                coefficients=[[float(r['offset']),float(r['cross'].real),float(r['cross'].imag)]
                              for r in rows[ids]],
                triples=[encode(t) for t in all_rows],kept=[encode(t) for t in kept],
                home_zero=[encode(t) for t in all_rows if t[1]==0],
                unmoved=int(rows['stay'][all_rows[:,5:]].all(axis=1).sum()),
                test=calibrate(rows[ids],theta))
    return data,rows[ids],rows[kept[:,5:]],rows[all_rows[all_rows[:,1]==0,5:]]


def predict(g,G,F):
    """Proper gap between two receptions. F excludes stationary proper waits."""
    if g<0 or np.any(G<=0) or np.any(F<0):
        raise ValueError('domain')
    if not g:
        return G,np.zeros_like(G,dtype=bool)
    budget = -np.expm1(-g*G)*np.exp(g*F)
    missed = budget>=1
    return -np.log1p(-np.where(missed,0.,budget))/g,missed


def limit(g,G,extra):
    """Largest F allowed by a gap increase of at most extra."""
    return np.log1p(-np.expm1(-g*extra)/np.expm1(g*G))/g


def durations(rows,g,f):
    """F is total first light flight, in source periods. Relay fit is immediate."""
    d = np.diff(rows['write'],axis=1)
    if not np.all(d[:,0]==d[:,1]) or not np.all(rows['age']==rows['age'][:,0,None]):
        raise ValueError('unmatched')
    total = f*d.sum(axis=1)
    # Two equal comoving legs. Half of the conformal interval is outbound.
    first = -np.log1p(.5*np.expm1(-g*total))/g if g else .5*total
    return np.column_stack([np.zeros_like(total),first,total])


def panel(rows,theta,g,f):
    target = rows[:,1:]
    G = target['age']
    F = durations(rows,g,f)[:,1:]
    later,fail = predict(g,G,F)
    if np.any(fail):
        return dict(missed=fail.sum(axis=0).tolist())
    p = cf.plus(target,theta*G)
    q = cf.plus(target,theta*later)
    return dict(**contrast(target,p,q),relay=contrast(target[:,0],p[:,0],q[:,0]),
                returned=contrast(target[:,1],p[:,1],q[:,1]),
                max_change=float(np.max(later-G)))


def frequency(rows,theta,g,f,relay=False,cells=4096):
    """Bound log probability on closed frequency bands. Include both send and receive."""
    original = rows
    F = durations(rows,g,f)
    if not relay:
        F = F[:,::2]
        rows = rows[:,::2]
    ages = rows['age']
    elapsed,miss = predict(g,ages,F)
    if miss.any():
        return None
    data = rows.ravel()
    gap = elapsed.ravel()
    levels,index = np.unique(gap,return_inverse=True)
    index = index.ravel()
    ref = cf.score(data,theta)
    base = np.where(data['plus'],data['offset'],1-data['offset'])
    c = np.where(data['plus'],data['cross'],-data['cross'])
    radius = np.pi/cells
    rem = .5*np.abs(c)*(gap*radius)**2
    # log p <= log p0 + (p-p0)/p0 and |p''| <= |c| gap^2.
    best = np.empty(2*cells)
    upper = np.empty_like(best)
    angles = (np.arange(2*cells)+.5)*(2*radius)
    for start in range(0,len(angles),128):
        sl = slice(start,start+128)
        z = c*np.exp(-1j*np.outer(angles[sl],levels))[:,index]
        p = base+z.real
        if p.min()<=0 or p.max()>=1:
            raise ArithmeticError('ambiguous grid probability')
        best[sl] = np.log(p).sum(axis=1)
        slope = ((gap*z.imag)/p).sum(axis=1)
        upper[sl] = best[sl]+radius*abs(slope)+(rem/p).sum(axis=1)
    def report(n):
        sl = slice(n*cells,(n+1)*cells)
        i = int(best[sl].argmax()+sl.start)
        return dict(phase=float(angles[i]),lower=float(ref-max(upper[sl])-1.e-8),
                    sampled=float(ref-best[i]))
    bands = [report(0),report(1)]
    if any(k['sampled']-k['lower']>=.005 for k in bands):
        if cells>=65536:
            raise ArithmeticError('clock envelope unresolved')
        return frequency(original,theta,g,f,relay,cells*2)
    return dict(cells=cells,reference=ref,first=bands[0],second=bands[1])


def run():
    raw = (HERE/'manifest.json').read_bytes()
    if sha256(raw).hexdigest()!=HASH:
        raise ValueError('different release')
    book = json.loads(raw)
    clock = json.loads((HERE/'modular_clock.json').read_bytes())['L1']
    theta = clock['best']['phase']
    direct = clock['best']['log_delay_scale']
    phases = dict(main=theta,low=clock['outer'][0][0]['phase'],
                  high=clock['outer'][0][1]['phase'],turn=theta+2*np.pi)
    rates = [.01,.03,.05,.1,direct]
    data = {k:read(k,book,theta) for k in book if k.startswith('L2-')}
    grid = {}
    pooled = [np.concatenate(block) for block in list(zip(*data.values()))[1:]]
    all_signs,kept,zero = pooled
    for tag,period in phases.items():
        block = {}
        for g in rates:
            block[str(g)] = {str(f):panel(kept,period,g,f) for f in [0.,.25,.5,1.]}
        grid[tag] = block
    profiles = {str(g):{str(f):frequency(kept,theta,g,f)
                         for f in [.25,.5,1.]} for g in rates}
    profiles['equal'] = frequency(kept,theta,0.,0.)
    relay = {str(g):{str(f):frequency(kept,theta,g,f,True)
                      for f in [.25,.5,1.]} for g in rates}
    relay['equal'] = frequency(kept,theta,0.,0.,True)
    lengths = np.diff(kept['write'][:,[0,2]],axis=1).ravel()
    ages = kept['age'][:,0]
    def tight(g,eps):
        values = limit(g,ages,eps)/lengths
        i = int(np.argmin(values))
        return dict(f=float(values[i]),G=int(ages[i]),lag=int(lengths[i]))
    return dict(archive=HASH,phases=phases,histories={k:v[0] for k,v in data.items()},
                unique=calibrate(all_signs,theta),unmoved=calibrate(all_signs[all_signs['stay']],theta),
                n=len(kept),profiles=profiles,relay=relay,ages=np.bincount(ages).tolist(),grid=grid,
                zero={str(g):panel(zero,theta,g,1.) for g in rates},
                limits={str(g):{str(e):tight(g,e) for e in [.1,.5,1.]} for g in rates})


if __name__=='__main__':
    doc = run()
    (HERE/'gap_clock.json').write_text(json.dumps(doc,indent=2,allow_nan=False)+'\n')
    print(doc['n'],doc['ages'],doc['unique'],doc['unmoved'])
    for rate,row in doc['grid']['main'].items():
        print(rate,[r.get('missed',round(r.get('gain',0.),4)) for r in row.values()],
              doc['limits'][rate]['1.0'])
