"""Read a delayed comparison and test the distance that a local information cost would require."""
import json
from math import exp,log,pi,sqrt

import numpy as np

from ..chime import sphere
from ..unison_weave import gate
from . import clock_fit, journal_range, repeated, return_clock
from .latency import packet
from .remote_trips import HERE, KEYS, Visits

AREA = 1.6309682414
BITS = 320*AREA/(4*log(2))
PLANCK = sqrt(4*pi/(320*AREA))
FACTOR = log(3)/(2*pi)


def cap(bits,legs):
    # proper duration in units of the de Sitter radius
    return log(sqrt(BITS/bits)/legs)


def four(info,book):
    words = sphere._codes(info).reshape(book.n,book.T,3)
    panel = list(gate.rows(info['partners']))
    for i in range(book.T):
        x = info['initial_loads'] if i==0 else book.ends[i-1]
        for c,a,b,d in panel:
            if x[c]!=1 or x[d]!=1 or (x[a]==1)==(x[b]==1):
                continue
            left,right = [gate.outside(words[k,i,0]) for k in (c,d)]
            if (left,right) not in gate.JOINT:
                raise ValueError('not a seat')
            if left==0:
                d,b,a,c = c,a,b,d
                left,right = right,left
            if right!=0 or left not in (1,2):
                raise ValueError('not one far observer')
            yield dict(w=i+1,D=d,C=c,path=[d,b,a,c],report=right,partner_report=left)


def affected(book):
    # At most the hands at the two ends and their later contacts can change.
    reachable = [1<<i for i in range(book.n)]
    result = [None]*book.M
    for i in reversed(range(book.M)):
        a,b = book.pair[i]
        result[i] = reachable[a] = reachable[b] = reachable[a]|reachable[b]
    return result


def delayed(info,book):
    reach = affected(book)
    loc = {}
    for i,(a,b) in enumerate(book.pair):
        loc[a,b] = loc[b,a] = i
    for w in range(2,book.T):
        for i,(a,b) in enumerate(book.pair):
            h = (w-1)*book.M+i
            u,v,x,y,coin = book.raw[h]
            if (u+v)%2==0 or repeated.option(book,h) is None:
                continue
            for c,rival in [(a,b),(b,a)]:
                delta = y-x if c==a else x-y
                for d in info['partners'][c]:
                    k = loc[c,d]
                    if k>=i or (reach[i]>>d)&1:
                        continue
                    obs = book.raw[w*book.M+k]
                    j = book.pair[k].index(c)
                    if obs[j]+delta not in (0,1,2):
                        raise ValueError('missing alternative')
                    yield dict(w=w,D=d,C=c,path=[d,c],third=rival,seam=book.edge[i],
                               receiver_seam=book.edge[k],winner=int(coin),
                               incoming=obs[j],alternative=obs[j]+delta)


def select(rows):
    out = {}
    for r in sorted(rows,key=lambda x:(x['w'],x['C'],x.get('seam',0))):
        out.setdefault(r['D'],r)
    return list(out.values())


def clocks(data,rows,T,legs):
    # Intervals are timed at the hand origin. Readout may occur at another home.
    use = np.zeros(len(data),bool)
    for r in rows:
        outward = T-legs*(len(r['path'])-1)
        use |= ((data['origin']==r['D'])&(data['write']-data['age']>=r['w'])&
                (data['write']<=outward))
    d = data[use]
    for b in np.unique(d['origin']):
        t = d[d['origin']==b]
        if np.any(t['write'][:-1]>t['write'][1:]-t['age'][1:]):
            raise ValueError('overlap')
    return d


def paths(info,parents,rows):
    for r in rows:
        p = r['path']
        for a,b in zip(p,p[1:]):
            if a not in parents[b] or b not in parents[a]:
                raise ValueError('missing causal reference')
        if p[0]!=r['D'] or p[-1]!=r['C'] or info['passes']<2*len(p)-1:
            raise ValueError('bad path')


def reads(key,theta):
    info,tape,signs,*_ = packet(key)
    digest = json.loads((HERE/'manifest.json').read_bytes())[key]['receipts'][0]['active_sha256']
    parents,*_ = journal_range.active_chain(info,tape,signs,digest)
    book = Visits(key)
    data,err = return_clock.read(key,theta)
    if err[-1]>1.e-5:
        raise ValueError('phase replay')
    result = {}
    samples = {}
    for label,reader in [('four',four),('next',delayed)]:
        events = list(reader(info,book))
        rows = select(events)
        paths(info,parents,rows)
        result[label] = dict(eligible=len(events),receivers=len(rows),events=rows)
        samples[label] = {legs:clocks(data,rows,book.T,legs) for legs in (1,2)}
    return dict(T=book.T,sign_error=err[-1],**result),samples


def phase_cells(d,limit,mirror,n):
    # Maximize p(phi) over each closed interval. Include endpoints at turns.
    base = np.where(d['plus'],d['offset'],1-d['offset'])[:,None]
    c = np.where(d['plus'],d['cross'],-d['cross'])[:,None]
    grid = np.linspace(0,limit,n+1)
    def peak(z):
        ends = (z*np.exp(-1j*grid)).real
        best = np.maximum(ends[:,:-1],ends[:,1:])
        arg = np.angle(z)%(2*pi)
        inside = (grid[:-1]<=arg)&(arg<=grid[1:])
        return np.where(inside,abs(z),best)
    p = peak(c)
    if mirror:
        p = np.maximum(p,peak(c.conj()))
    return np.log(base+p+1.e-13)


def allocate(cells):
    n = cells.shape[1]
    v = np.zeros(n+1)
    prior = np.arange(n+1)[:,None]-np.arange(n)
    idx = np.maximum(prior,0)
    for row in cells:
        # All proposed allocations with total budget at most n.
        v = np.where(prior>=0,v[idx]+row,-np.inf).max(axis=1)
    return float(v[-1])


def score(panel,theta,limit,mirror=False,n=128):
    ref = relaxed = joint = 0.
    groups = 0
    for d in panel:
        ref += clock_fit.score(d,theta)
        cells = phase_cells(d,limit,mirror,n)
        relaxed += cells.max(axis=1).sum()
        for b in np.unique(d['origin']):
            x = cells[d['origin']==b]
            joint += x.max() if len(x)==1 else allocate(x)
            groups += 1
    return dict(n=sum(map(len,panel)),origins=groups,plus=sum(int(d['plus'].sum()) for d in panel),
                separate=float(ref-relaxed-1.e-7),joint=float(ref-joint-1.e-7))


def scenarios(records,theta):
    values = {}
    for rate,step in [('planck',PLANCK),('matched',theta/FACTOR)]:
        for label in ['four','next']:
            for legs in (1,2):
                for bits in (1,.5):
                    per = {}
                    for key,r in records.items():
                        log10 = []
                        limit = cap(bits,legs)
                        for row in r[label]['events']:
                            n = r['T']-legs*(len(row['path'])-1)-row['w']
                            if n>=0:
                                # log of allowed area cost in bits, with the horizon at zero m.
                                log10.append((log(BITS)-2*(step*n+log(legs)))/log(10))
                        per[key] = dict(n=len(log10),excluded=sum(v<log(bits)/log(10) for v in log10),
                                        smallest=min(log10),largest=max(log10))
                    values[f'{rate}_{label}_{legs}_{bits}'] = dict(duration=limit,phase=limit*FACTOR,
                                                                  records=per)
    return values


def run():
    theta = json.loads((HERE/'modular_clock.json').read_bytes())['L1']['best']['phase']
    records,samples = {},{}
    for key in KEYS:
        records[key],samples[key] = reads(key,theta)
    tests = {}
    for label in ['four','next']:
        for legs in (1,2):
            ds = [p[label][legs] for p in samples.values()]
            for bits in (1,.5):
                limit = cap(bits,legs)*FACTOR
                trials = {}
                for sample in ['all','long','stay']:
                    group = [d if sample=='all' else d[d['age']>=2] if sample=='long' else d[d['stay']]
                             for d in ds]
                    trials[sample] = dict(positive=score(group,theta,limit),either=score(group,theta,limit,True))
                    if bits==1 and sample=='all':
                        trials[sample]['runs'] = {k:score([d],theta,limit) for k,d in zip(KEYS,group,strict=True)}
                tests[f'{label}_{legs}_{bits}'] = trials
    return dict(bits=BITS,theta=theta,planck=PLANCK,records=records,
                scenarios=scenarios(records,theta),scores=tests)


if __name__=='__main__':
    doc = run()
    (HERE/'rim_range.json').write_text(json.dumps(doc,indent=2,allow_nan=False)+'\n')
    for k,r in doc['records'].items():
        print(k,[(w,r[w]['eligible'],r[w]['receivers']) for w in ['four','next']])
    for k,r in doc['scores'].items():
        print(k,[(v,t['positive']['n'],round(t['positive']['separate'],3),round(t['positive']['joint'],3),
                  round(t['either']['joint'],3)) for v,t in r.items()])
