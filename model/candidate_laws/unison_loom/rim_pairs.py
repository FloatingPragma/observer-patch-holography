"""Can the same two homes read late switched loads in the other direction?"""
import json
from math import log

import numpy as np

from . import rim_range as rr, return_clock
from .remote_trips import HERE,KEYS,Visits
from .latency import packet


def change_until(book,h):
    """Use a single different choice, and carry every resulting change to the next write."""
    w,i = divmod(h,book.M)
    a,b = book.pair[i]
    _,_,x,y,_ = book.raw[h]
    delta = {a:y-x,b:x-y}
    checks = {}
    for k in range(h+1,(w+2)*book.M):
        if k==(w+1)*book.M and not book.continuing(w,delta):
            return {}
        j = k%book.M
        l,r = book.pair[j]
        if l not in delta and r not in delta:
            continue
        u,v,c,d,win = book.raw[k]
        dl,dr = delta.pop(l,0),delta.pop(r,0)
        if k>=(w+1)*book.M:
            if dl:
                checks[l,r] = u+dl
            if dr:
                checks[r,l] = v+dr
        total = u+v+dl+dr
        left = (total+win)//2
        if left!=c:
            delta[l] = left-c
        if total-left!=d:
            delta[r] = total-left-d
        if not delta:
            break
    return checks


def extended(info,book):
    reach = rr.affected(book)
    loc = {p:i for i,x in enumerate(book.pair) for p in (x,x[::-1])}
    for w in range(2,book.T):
        for i,(a,b) in enumerate(book.pair):
            h = (w-1)*book.M+i
            u,v,_,_,coin = book.raw[h]
            if (u+v)%2==0:
                continue
            possible = [(c,d) for c in [a,b] for d in info['partners'][c] if not (reach[i]>>d)&1]
            if not possible:
                continue
            changed = change_until(book,h)
            for c,d in possible:
                if (c,d) not in changed:
                    continue
                k = loc[c,d]
                if not k<i:
                    raise ValueError('prior communication')
                obs = book.raw[w*book.M+k]
                j = book.pair[k].index(c)
                yield dict(w=w,D=d,C=c,path=[d,c],third=b if c==a else a,seam=book.edge[i],
                           receiver_seam=book.edge[k],winner=int(coin),
                           incoming=obs[j],alternative=changed[c,d])


def combine(first,later,legs):
    result = {}
    for row in later:
        result.setdefault((row['C'],row['D']),[]).append(row)
    for a in first:
        c,d = a['C'],a['D']
        for b in result.get((d,c),[]):
            if b['w']<a['w']+2:
                continue
            r = dict(D=d,C=c,start=a['w'],end=b['w']-1,early=a,late=b)
            if legs==1:
                yield r
                continue
            for v in result.get((c,d),[]):
                if v['w']>=b['w']+2:
                    yield dict(r,back=v)


def select(rows):
    out = {}
    for row in sorted(rows,key=lambda r:(r['start']-r['end'],r['start'],r['C'],
                            r['early']['seam'],r['late']['seam'],r.get('back',{}).get('w',0))):
        out.setdefault(row['D'],row)
    return list(out.values())


def signs(d,rows):
    mask = np.zeros(len(d),bool)
    for r in rows:
        take = (d['origin']==r['D'])&(d['write']-d['age']>=r['start'])&(d['write']<=r['end'])
        r['hands'] = [[int(v[x]) for x in ('write','age','end','plus')] for v in d[take]]
        h = d[take]
        if np.any(h['write'][:-1]>h['write'][1:]-h['age'][1:]) or (take&mask).any():
            raise ValueError('overlap')
        mask |= take
    return d[mask]


def evaluate(panel,rows,legs,theta):
    selected = [r for group in rows.values() for r in group['pairs']]
    result = {}
    for bits in [1,.5]:
        u = rr.cap(bits,legs)
        point = {}
        for name,step in [('Planck',rr.PLANCK),('matched',theta/rr.FACTOR)]:
            bounds = [(log(rr.BITS)-2*log(legs)-2*step*(x['end']-x['start']))/log(10) for x in selected]
            point[name] = dict(excluded=sum(v<log(bits)/log(10) for v in bounds),
                               log10_min=min(bounds),log10_max=max(bounds))
        cap = u*rr.FACTOR
        tests = {}
        for name in ['all','long','stationary']:
            ds = [d if name=='all' else d[d['age']>=2] if name=='long' else d[d['stay']] for d in panel]
            tests[name] = dict(positive=rr.score(ds,theta,cap),either=rr.score(ds,theta,cap,True))
            if name=='all' and bits==1:
                tests[name]['runs'] = {key:rr.score([d],theta,cap) for key,d in zip(KEYS,ds,strict=True)}
        result[str(bits)] = dict(point=point,scores=tests)
    return dict(n=len(selected),changes=sum(r['count'] for r in rows.values()),
                runs=rows,comparisons=result)


def run():
    theta = json.loads((HERE/'modular_clock.json').read_bytes())['L1']['best']['phase']
    rows,signals = {},{}
    for key in KEYS:
        info,*_ = packet(key)
        book = Visits(key)
        early = list(rr.delayed(info,book))
        data = return_clock.read(key,theta)[0]
        for label,later in [('original',early),('extended',list(extended(info,book)))]:
            for legs in [1,2]:
                tag = label+str(legs)
                pairs = list(combine(early,later,legs))
                chosen = select(pairs)
                signals.setdefault(tag,[]).append(signs(data,chosen))
                rows.setdefault(tag,{})[key] = dict(count=len(pairs),pairs=chosen)
    return {k:evaluate(signals[k],p,int(k[-1]),theta) for k,p in rows.items()}


if __name__=='__main__':
    doc = run()
    (HERE/'rim_pairs.json').write_text(json.dumps(doc,indent=2,allow_nan=False)+'\n')
    for name,r in doc.items():
        print(name,r['n'],r['changes'])
        for k,s in r['comparisons'].items():
            print(k,s['point']['Planck']['excluded'],[(v,y['positive']['n'],round(y['positive']['joint'],3),
                      round(y['either']['joint'],3)) for v,y in s['scores'].items()])
