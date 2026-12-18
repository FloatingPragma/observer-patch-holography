"""Can an isolated load choice come back to its sender in actual Loom measurements?"""
from collections import Counter
import json
import numpy as np

from ..chime import sphere
from . import reader
from .latency import packet
from .law import HERE, BOOKINGS


class Visits:
    """Index the two endpoint records of every appointment and validate their contents."""

    def __init__(self,key,reverse=False):
        info,tape,self.signs,*_ = packet(key)
        mesh = reader.layout(info)
        self.n = mesh.n
        self.T = info['passes']
        self.M = len(mesh.pair)
        if reverse:
            from ..unison.candidate import appointments
            sites,pairs,ids,*_ = appointments(info)
            layers = sphere._layers(pairs,sites,False)
            order = np.concatenate([np.array(ids)[ids0] for ids0,*_ in layers])
        else:
            order = np.concatenate(mesh.visits)
        if sorted(order)!=list(range(self.M)):
            raise ValueError('bad contact order')
        a,b = mesh.pair[order].T
        i,j = mesh.slot[order].T
        codes = sphere._codes(info).reshape(self.n,self.T,3).transpose(1,0,2).astype(int)
        first,second = codes[:,a,i],codes[:,b,j]
        u,v,x,y = first//27,first//9%3,first//3%3,first%3
        win = (tape['lo'][:,order]>tape['hi'][:,order]).astype(int)
        if (np.any(27*v+9*u+3*y+x!=second) or np.any(x+y!=u+v)
                or np.any(x!=(u+v+win)//2)):
            raise ValueError('nonmatching readings')
        after = codes//3%3
        before = codes//27
        if (np.any(after[:,:,:-1]!=before[:,:,1:]) or np.any(after[:-1,:,-1]!=before[1:,:,0])
                or np.any(before[0,:,0]!=info['initial_loads'])
                or np.any(after[-1,:,-1]!=info['final_loads'])):
            raise ValueError('missing load')
        self.ends = after[:,:,-1].tolist()
        self.stock = [(row.count(0),row.count(2)) for row in self.ends]
        if any((bool(q and r)!=(w<self.T-1)) for w,(q,r) in enumerate(self.stock)):
            raise ValueError('wrong terminal time')
        if not np.array_equal((before!=after).any(axis=2),self.signs!=0):
            raise ValueError('wrong sign trigger')
        # A total order must preserve each home's appointment list.
        stamp = np.empty((self.n,3),int)
        stamp[a,i] = stamp[b,j] = np.arange(self.M)
        if (np.diff(stamp,axis=1)<=0).any():
            raise ValueError('inconsistent appointments')
        self.edge = order.tolist()
        self.pair = list(zip(a.tolist(),b.tolist()))
        self.slot = [{p:s,q:t} for (p,q),s,t in zip(self.pair,i.tolist(),j.tolist())]
        self.raw = list(zip(*(z.ravel().tolist() for z in [u,v,x,y,win])))
        upcoming = [self.T*self.M]*self.n
        self.next = [None]*len(self.raw)
        for h in reversed(range(len(self.raw))):
            p,q = self.pair[h%self.M]
            self.next[h] = {p:upcoming[p],q:upcoming[q]}
            upcoming[p] = upcoming[q] = h

    def address(self,h):
        t,i = divmod(h,self.M)
        return [t+1,self.edge[i]]

    def continuing(self,t,other):
        # Altered minus observed. Total load is the same in both branches.
        a,b = self.stock[t]
        for p,z in other.items():
            old = self.ends[t][p]
            a += ((old+z)==0)-(old==0)
            b += ((old+z)==2)-(old==2)
        return a>0 and b>0

    def probe(self,h,detail=False):
        """Compare the two launches until the first clean return, loss or stopping.

        Before coalescence a unit difference lives at each of just two
        homes. At the next affected contact the sum changes by one or
        zero. The same sign sends a unit to exactly one output or cancels
        both differences. No private links or outcomes enter this step.
        """
        u,v,x,y,_ = self.raw[h]
        p,q = self.pair[h%self.M]
        a,b = (p,q) if v==1 else (q,p)
        sign = u+v-2
        if abs(sign)!=1:
            raise ValueError('not an isolated launch')
        sent = (x if a==p else y)==1
        delta = {p:y-x,q:x-y}
        upcoming = self.next[h].copy()
        prev = h
        carrier = b
        path = [a,b]
        tag = [self.address(h)]
        first_remote = None
        while True:
            k = min(upcoming.values())
            if k>=len(self.raw):
                return 'end',None
            if prev//self.M<k//self.M and not self.continuing(prev//self.M,delta):
                return 'stop',None
            i = k%self.M
            left,right = self.pair[i]
            l,r,c,d,win = self.raw[k]
            alt = l+r+delta.pop(left,0)+delta.pop(right,0)
            new = (alt+win)//2
            changed = {left:new-c,right:alt-new-d}
            for node,z in changed.items():
                upcoming.pop(node,None)
                if z:
                    delta[node] = z
                    upcoming[node] = self.next[k][node]
            if carrier in changed:
                peer = right if carrier==left else left
                if (l if carrier==left else r)!=1+sign*sent:
                    raise ValueError('lost carrier')
                if peer==a:
                    # The partner value is measured *before* applying the return contact.
                    crossed = (r if carrier==left else l)
                    if not sent:
                        crossed = alt-(1+sign)
                    if crossed!=1:
                        return 'collision',None
                    dest = (c if a==left else d)
                    enter = (dest if sent else dest+changed[a])==1+sign
                    out = dict(launch=self.address(h),contact=self.address(k),sender=a,via=b,
                        inbound=carrier,kind=sign,sent=sent,incoming=(l if carrier==left else r),
                        reunion=not delta,steps=3*(k//self.M-h//self.M)+self.slot[i][a]-self.slot[h%self.M][a],
                        move_home=sent and enter,enters_if_sent=enter,
                        first_remote=first_remote)
                    if detail:
                        out.update(path=path+[a],moves=tag+[self.address(k)])
                    return 'heard',out
                # A relay must have a single in both branches before the appointment.
                if (r if carrier==left else l)!=1 or alt!=(l+r+(-sign if sent else sign)):
                    return 'collision',None
                if not changed[carrier]:
                    carrier = peer
                    path.append(peer)
                    tag.append(self.address(k))
                    if first_remote is None:
                        first_remote = [peer,*self.address(k)]
                if delta[carrier]!=(-sign if sent else sign):
                    raise ValueError('not a single discrepancy')
            if not delta:
                raise ValueError('unseen reunion')
            prev = k

    def scan(self):
        counts = Counter()
        found = []
        for h,(u,v,*_) in enumerate(self.raw):
            if (u+v)%2:
                reason,event = self.probe(h,True)
                counts[reason] += 1
                if event is not None:
                    found.append(event)
        return dict(sorted(counts.items())),sorted(found,key=lambda r:r['launch'])


def shuttle(event):
    """The offered return would carry the load into A if it left A."""
    return (event['enters_if_sent'] and len(event['path'])==5
            and event['inbound']==event['via'])


def four(event):
    return event['sent'] and shuttle(event)


def ledger(key):
    counts,events = Visits(key).scan()
    if (counts,events)!=Visits(key,True).scan():
        raise ValueError('different return on the second legal order')
    sent = [x for x in events if x['sent']]
    returned = [x for x in sent if x['move_home']]
    strict = [x for x in events if x['reunion']]
    complete = [x for x in events if four(x)]
    denied = [x for x in events if shuttle(x) and not x['sent']]
    groups = Counter(tuple(x['path'][:3]) for x in complete)
    repeated = []
    for trio,n in sorted(groups.items()):
        if n<2:
            continue
        group = [x for x in complete if tuple(x['path'][:3])==trio]
        repeated.append(dict(route=list(trio),kinds=[x['kind'] for x in group],
            contacts=[x['moves'] for x in group]))
    # Retain launch addresses for the full audit. Save detailed four-leg paths
    # and all examples for sender 0. 'path' is the crossing alternative, ending
    # with the receiving contact whether or not the unit actually goes home.
    return dict(counts=counts,sent=len(sent),moved_back=len(returned),
                distant=sum(x['first_remote'] is not None for x in sent),
                strict=len(strict),strict_distant=sum(x['first_remote'] is not None for x in strict),
                strict_shuttles=sum(x['reunion'] for x in complete),
                shuttles=len(complete),negative=len(denied),repeated=repeated,
                heard=[x['launch'] for x in events],
                selected=[x for x in events if shuttle(x) or x['sender']==0])


def run():
    return {f'L{l}-{s}':ledger(f'L{l}-{s}') for l,s in BOOKINGS}


if __name__=='__main__':
    data = run()
    # Keep one JSON row per selected itinerary for manual review.
    body = json.dumps(data,separators=(',',':'),allow_nan=False)
    body = body.replace('{"launch"', '\n{"launch"').replace('"L1-', '\n"L1-').replace('"L2-', '\n"L2-')
    (HERE/'load_signal.json').write_text(body+'\n')
    for key,row in data.items():
        print(key,row['counts'],row['shuttles'],row['negative'])
    for l in ('L1','L2'):
        rows = [r for k,r in data.items() if k.startswith(l)]
        print(l,sum([Counter(x['counts']) for x in rows],Counter()))
        print({k:sum(x[k] for x in rows) for k,v in rows[0].items() if type(v)==int})
