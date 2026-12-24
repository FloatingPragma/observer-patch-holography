"""A distance budget for a chain of comparisons, independent of clock rates."""
from collections import defaultdict
import json
from math import sqrt

from . import rim_pairs,rim_range as rr
from .latency import packet
from .remote_trips import HERE,KEYS,Visits


def immediate(info,book):
    # An odd choice at one seam changes an incoming load later in this
    # same write. Keep only the first possible contact at the receiver.
    for w in range(2,book.T+1):
        for i,(a,b) in enumerate(book.pair):
            h = (w-1)*book.M+i
            u,v,x,y,_ = book.raw[h]
            if (u+v)%2==0:
                continue
            delta = {a:y-x,b:x-y}
            reached = {a,b}
            for j in range(i+1,book.M):
                p,q = book.pair[j]
                if p not in reached and q not in reached:
                    continue
                l,r,m,n,coin = book.raw[(w-1)*book.M+j]
                dl,dr = delta.pop(p,0),delta.pop(q,0)
                for c,d,old,diff in [(p,q,l,dl),(q,p,r,dr)]:
                    if diff and c in (a,b) and d not in reached:
                        yield dict(w=w,C=c,D=d,third=b if c==a else a,
                                   seam=book.edge[i],receiver_seam=book.edge[j],
                                   incoming=old,alternative=old+diff)
                reached.update((p,q))
                new = (l+r+dl+dr+coin)//2
                if new!=m:
                    delta[p] = new-m
                if l+r+dl+dr-new!=n:
                    delta[q] = l+r+dl+dr-new-n
                if not delta:
                    break


def links(rows,lag):
    return [dict(a=v['C'],b=v['D'],t=v['w']-1,u=v['w']+lag,receipt=v) for v in rows]


def distinct(legs):
    # One edge per pair of endpoints. Same versions can have several witnesses.
    choices = {}
    for x in sorted(legs,key=lambda x:(x['u'],x['t'],x['a'],x['b'],x['receipt']['seam'])):
        choices.setdefault((x['a'],x['b'],x['t'],x['u']),x)
    return list(choices.values())


def alternating(early,edges):
    index = defaultdict(list)
    for x in edges:
        index[x['a'],x['b']].append(x)
    for row in early:
        t,a,b = row['w'],row['D'],row['C']
        chain = []
        while True:
            e = next((x for x in index[a,b] if x['t']>=t),None)
            if e is None:
                break
            chain.append(e)
            t,a,b = e['u'],b,a
        yield row,chain


def pair(a,b):
    return (min(a,b),max(a,b))


def network(early,edges,n,T):
    # For every candidate anchor follow the earlier measurements backwards.
    # Propagate the earliest opening of each pair as one distinct bit.
    origins = {}
    for r in early:
        k = pair(r['D'],r['C'])
        origins.setdefault(k,len(origins))
    marks = [[0]*n for _ in range(T+1)]
    for r in early:
        marks[r['w']][r['D']] |= 1<<origins[pair(r['D'],r['C'])]
    arrivals = [[] for _ in range(T+1)]
    outgoing = [[] for _ in range(T+1)]
    for e in edges:
        arrivals[e['u']].append(e)
        outgoing[e['t']].append(e)
    for t in range(1,T+1):
        for i in range(n):
            marks[t][i] |= marks[t-1][i]
        for e in arrivals[t]:
            marks[t][e['b']] |= marks[e['t']][e['a']]
    memo = {}
    def after(t,a,mask):
        key = (t,a,mask)
        if key in memo:
            return memo[key]
        best = (0,())
        if t<T:
            best = after(t+1,a,mask)
            for e in by_site[t].get(a,[]):
                b = e['b']
                index = origins.get(pair(a,b))
                credit = int(index is not None and mask>>index&1)
                k,chain = after(e['u'],b,mask)
                if credit+k>best[0]:
                    best = (credit+k, (dict(e,credit=credit),)+chain)
        memo[key] = best
        return best
    by_site = [defaultdict(list) for _ in range(T+1)]
    for i,q in enumerate(outgoing):
        for e in q:
            by_site[i][e['a']].append(e)
    # Only the start of a real edge can improve a path.
    result = dict(count=0)
    for t in range(T-1,0,-1):
        for a in by_site[t]:
            if T-t<=result['count'] or not marks[t][a]:
                continue
            k,chain = after(t,a,marks[t][a])
            if k>result['count']:
                result = dict(count=k,t=t,home=a,legs=chain)
            if len(memo)>250000:
                memo.clear()
    return result


def certify(result,early,edges,n):
    # Exhibit a causal prefix from the exterior observation for every charged pair.
    labels = result['t']
    start = result['home']
    route = [[None]*n for _ in range(labels+1)]
    route[labels][start] = []
    by_time = defaultdict(list)
    for e in edges:
        if e['u']<=labels:
            by_time[e['t']].append(e)
    for t in range(labels-1,0,-1):
        route[t] = route[t+1].copy()
        for e in by_time[t]:
            suffix = route[e['u']][e['b']]
            if suffix is None:
                continue
            old = route[t][e['a']]
            if old is None or len(old)>len(suffix)+1:
                route[t][e['a']] = [e]+suffix
    witnesses = []
    pairs = {pair(e['a'],e['b']) for e in result['legs'] if e['credit']}
    for key in sorted(pairs):
        candidates = [(v,route[v['w']][v['D']]) for v in early if v['w']<=labels and
                      pair(v['D'],v['C'])==key and route[v['w']][v['D']] is not None]
        v,path = min(candidates,key=lambda vp:len(vp[1]))
        witnesses.append(dict(early=v,path=path))
    result['prefix'] = witnesses


def repeated_rim(info,book):
    # Keep the original orientation even when the opposite end was far.
    trials = defaultdict(list)
    for v in rr.four(info,book):
        p = v['path']
        far = p[1]>p[2]
        if not far:
            p = p[::-1]
        start = info['initial_loads'] if v['w']==1 else book.ends[v['w']-2]
        trials[tuple(p),tuple(start[x] for x in p)].append((v['w'],far))
    switches = []
    for (p,x),rows in trials.items():
        for (i,f),(j,g) in zip(rows,rows[1:]):
            if f!=g:
                switches.append(dict(D_to_C=p,initial=x,first=i,second=j,far_first=f))
    return dict(groups=len(trials),repeated=sum(len(v)>1 for v in trials.values()),
                switches=switches)


def consequences(k):
    return dict(max_bits=rr.BITS/k**2,minimum_speed=max(0.,(1/sqrt(rr.BITS)-1/k)/2),
                horizon_bits_needed=k**2)


def trial(key):
    info,*_ = packet(key)
    book = Visits(key)
    early = list(rr.delayed(info,book))
    later = links(list(rim_pairs.extended(info,book)),1)
    now = links(list(immediate(info,book)),0)
    result = dict(T=book.T)
    for label,legs in [('isolated',links(early,1)),('next',later),('same',now),('both',later+now)]:
        edges = distinct(legs)
        rows = list(alternating(early,edges))
        event,chain = max(rows,key=lambda x:len(x[1]))
        result[label] = dict(count=len(edges),single=dict(early=event,legs=chain,count=len(chain)),
                             network=network(early,edges,book.n,book.T))
        block = result[label]
        certify(block['network'],early,edges,book.n)
        for name in ['network','single']:
            block[name]['bounds'] = consequences(block[name]['count'])
    result['repeat'] = repeated_rim(info,book)
    result['parents'] = {}
    for label,events in [('four',list(rr.four(info,book))),('next',early)]:
        counts = [(book.T-v['w'])//(len(v['path'])-1) for v in rr.select(events)]
        result['parents'][label] = dict(count=len(counts),largest=max(counts),
                                       ruled_out=sum(n*n>=rr.BITS for n in counts))
    return result


if __name__=='__main__':
    doc = {}
    for key in KEYS:
        doc[key] = trial(key)
        print(key,[(k,r['count'],r['single']['count'],r['network']['count'])
                   for k,r in doc[key].items() if k not in ['T','repeat','parents']],flush=True)
    (HERE/'rim_chain.json').write_text(json.dumps(doc,indent=2,allow_nan=False)+'\n')
