"""Can the same holder readings be visits by a free probe?"""
from collections import Counter, defaultdict
from hashlib import sha256
import json

import numpy as np

from . import balance
from .latency import packet
from .law import BOOKINGS, HERE
from .load_signal import Visits


def tracks(key, reverse=False):
    """Index observations by (local write, holder). Restart only at a sample.

    Each segment between samples has just one continuous chain through
    solitary comparisons. Visits checks the loads and both endpoints.
    """
    book = Visits(key, reverse)
    # Retain the opening measurement before the first appointment.
    first = {}
    for i,(p,q) in enumerate(book.pair):
        u,v = book.raw[i][:2]
        first.setdefault(p,u)
        first.setdefault(q,v)
    paths = []
    live = {}
    for t,row in enumerate([first]+book.ends):
        if t:
            for i,(p,q) in enumerate(book.pair):
                u,v,x,y,_ = book.raw[(t-1)*book.M+i]
                if u!=1 and v!=1:
                    live.pop(p,None)
                    live.pop(q,None)
                elif u!=v:
                    a,b = (p,q) if v==1 else (q,p)
                    if a not in live:
                        continue
                    dest = p if x!=1 else q
                    path = live.pop(a)
                    if (b in live or u+v!=2+path['kind']
                            or path['contacts'][-1][-1]!=a):
                        raise ValueError('ambiguous continuation')
                    path['contacts'].append((t,book.edge[i],a,b,dest))
                    live[dest] = path
        for a in range(book.n):
            if row[a]==1:
                if a in live:
                    raise ValueError('tag disappeared')
                continue
            if a not in live:
                path = dict(start=t,kind=row[a]-1,at=[],contacts=[(t,None,a,None,a)])
                paths.append(path)
                live[a] = path
            path = live[a]
            if row[a]!=1+path['kind'] or path['contacts'][-1][-1]!=a:
                raise ValueError('different endpoint')
            path['at'].append(a)
    for path in paths:
        # Remove the start marker and any unfinished interval after the last sample.
        end = path['start']+len(path['at'])-1
        path['contacts'] = [c for c in path['contacts'][1:] if c[0]<=end]
    return paths


def words(seq):
    """First end and one witness of each kind. Repeated visits need not be adjacent."""
    pos = defaultdict(list)
    found = {}
    for i,h in enumerate(seq):
        if pos[h]:
            a = pos[h][0]
            for k,indices in pos.items():
                if k==h:
                    continue
                if indices[-1]>a:
                    found.setdefault('comoving',[a,indices[-1],i])
                if len(indices)>=2:
                    found.setdefault('moving',sorted([a,i,indices[0],indices[-1]]))
                # k h k h
                if any(indices[0]<b<indices[-1] for b in pos[h]):
                    b = next(b for b in pos[h] if indices[0]<b<indices[-1])
                    found.setdefault('static',[indices[0],b,indices[-1],i])
        pos[h].append(i)
        if len(found)==3:
            break
    return found


def cuts(seq,mode):
    """Earliest end, remove the gap just before it. Count disjoint gap sets."""
    n = 0
    while (bad:=words(seq).get(mode)):
        n += 1
        seq = seq[bad[-1]:]
    return n


MODES = ('comoving','static','moving')


def audit(paths,stride=1):
    result = Counter({mode:0 for mode in MODES})
    for p in paths:
        seq = p['at'][(-p['start'])%stride::stride]
        if not seq:
            continue
        result.update(sampled=1,samples=len(seq),intervals=len(seq)-1,
                      changed=sum(x!=y for x,y in zip(seq,seq[1:])),
                      at_least_3=int(len(seq)>=3),at_least_4=int(len(seq)>=4))
        for mode,ids in words(seq).items():
            result[mode] += 1
            result[mode+'_breaks'] += cuts(seq,mode)
            if p['kind']==1:
                result[mode+'_double'] += 1
    return dict(sorted(result.items()))


def signal(key,paths):
    """Condition on load histories, compare orientation in independent noisy meters."""
    _,_,_,j,o,c,z,B = packet(key)
    y = c-o+balance.H*z@B.T
    panels = {}
    for mode in (*MODES,'all'):
        masks = {k:np.zeros_like(j) for k in ['move','hold','out','back','double','vacancy']}
        for p in paths:
            witness = words(p['at']).get(mode)
            if mode!='all' and witness is None:
                continue
            # Choose exactly the first witness per track, including every
            # intervening interval. Orient each contact away from its holder.
            lo,hi = (0,len(p['at'])-1) if witness is None else (witness[0],witness[-1])
            for t,e,a,b,d in p['contacts']:
                age = t-p['start']
                if not lo<age<=hi:
                    continue
                w = p['kind']*(1 if a>b else -1)
                if j[t-1,e]!=(w if a!=d else 0):
                    raise ValueError('bad flux')
                cases = ['hold'] if d==a else ['move','double' if p['kind']==1 else 'vacancy']
                if a!=d and mode in ('static','comoving'):
                    cases.append('out' if age<=witness[1] else 'back')
                for k in cases:
                    if masks[k][t-1,e]:
                        raise ValueError('reused contact')
                    masks[k][t-1,e] = w
        panels[mode] = {}
        for k,w in masks.items():
            n = int(np.sum(w*w))
            if n:
                var = (2*n+balance.ALPHA*balance.H**2*np.sum((w@B)**2))/balance.S
                panels[mode][k] = [n,float(np.sum(w*y)),float(var)]
    return panels


def join(rows):
    panels = {}
    for mode in rows[0]:
        bins = defaultdict(list)
        for r in rows:
            for k,x in r[mode].items():
                bins[k].append(x)
        panels[mode] = {}
        for k,x in sorted(bins.items()):
            n,u,v = np.sum(x,axis=0)
            panels[mode][k] = dict(n=int(n),estimate=float(u/n),sd=float(np.sqrt(v)/n))
    return panels


def response(key):
    """All solitary offers, before any path selection. Positive means prefer less linear work."""
    visits = Visits(key)
    _,_,_,_,o,c,_,_ = packet(key)
    counts = defaultdict(Counter)
    for i,(u,v,x,y,_) in enumerate(visits.raw):
        if (u+v)%2==0:
            continue
        t,k = divmod(i,visits.M)
        e = visits.edge[k]
        scores = {'opening':o[t,e]}
        if t:
            scores['previous'] = c[t-1,e]
        for name,score in scores.items():
            if score:
                counts[name].update(n=1,preferred=int(score*(x-y)<0))
    return counts


def rates(counts):
    """Uniform beta mixture. A common p for every selected comparison."""
    from scipy.optimize import brentq
    from scipy.special import betaln
    from math import log
    def case(n,preferred=0):
        k = preferred
        def ll(p):
            return k*log(p)+(n-k)*log(1-p)
        def bound(p):
            return betaln(k+1,n-k+1)-ll(p)-log(20)
        lo = brentq(bound,1.e-12,k/n) if k else 0.
        hi = brentq(bound,k/n,1.-1.e-12) if k<n else 1.
        return dict(n=n,preferred=k,rate=k/n,low=lo,high=hi,
                    gain45=ll(.5)-ll(.45),gain55=ll(.5)-ll(.55))
    return {name:case(**sum((row[name] for row in counts),Counter()))
            for name in counts[0]}


def run():
    reports = {}
    raw = {}
    bias = {}
    for l,s in BOOKINGS:
        key = f'L{l}-{s}'
        paths = tracks(key)
        if paths!=tracks(key,True):
            raise ValueError('order dependence')
        raw[key] = signal(key,paths)
        bias[key] = response(key)
        reports[key] = dict(segments=len(paths),sha256=sha256(json.dumps(paths).encode()).hexdigest(),
                            counts={str(step):audit(paths,step) for step in (1,2,4)},
                            signals=join([raw[key]]),response=rates([bias[key]]))
    for key,ids in [('L1',list(raw)[:4]),('L2',list(raw)[4:]),('L2_shorter',list(raw)[5:])]:
        counts = {}
        for step in ('1','2','4'):
            total = Counter()
            for k in ids:
                total.update(reports[k]['counts'][step])
            counts[step] = dict(sorted(total.items()))
        reports[key] = dict(counts=counts,signals=join([raw[i] for i in ids]),
                            response=rates([bias[i] for i in ids]))
    return reports


if __name__=='__main__':
    report = run()
    (HERE/'flight.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    for name,r in report.items():
        print(name,r['counts']['1'])
