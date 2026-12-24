"""Eliminate variable local processing with three pairs of arrival comparisons."""
import json
from hashlib import sha256
from math import expm1, exp

import numpy as np
from scipy.optimize import brentq

from . import clock_fit, journal_range, return_clock
from .gap_clock import HASH, HERE, distances, receive
from .remote_trips import KEYS


def archive(key):
    raw = (HERE/'manifest.json').read_bytes()
    if sha256(raw).hexdigest()!=HASH:
        raise ValueError('changed archive')
    info,tape,y,rc = receive(HERE/'records'/key)
    if rc!=json.loads(raw)[key]['receipts'] or rc[0]['active_sha256']!=rc[1]['active_sha256']:
        raise ValueError('different deliveries')
    chain = journal_range.active_chain(info,tape,y,rc[0]['active_sha256'])
    return y,distances(info['neighbors']).astype(int),chain


class Selection:
    """Version 1 is bit zero. Only measurement availability enters."""
    def __init__(self,D,available,T):
        self.D,self.T = D,T
        self.bits = [int.from_bytes(q.tobytes(),'little')
                     for q in np.packbits(available.T,axis=1,bitorder='little')]
        self.near = [np.flatnonzero(r==1).tolist() for r in D]
        self.table = [[int(t) for t in r] for r in D]
        self.cut = len(available)
        self.rays = [[None]*len(D) for _ in D]
        self.join = {}
        # For any receiver A and comparison site B, list the origins X
        # whose report first reaches B exactly d(A,B) labels after A.
        for a,row in enumerate(D):
            dx = self.table[a]
            hits = [mask<<n for mask,n in zip(self.bits,dx)]
            src = self.rays[a]
            for b,x in zip(*np.nonzero((D==row[:,None]+row[None,:])&(row[None,:]>0))):
                b,x = int(b),int(x)
                if src[b] is None:
                    src[b] = [0,[]]
                src[b][0] |= hits[x]
                src[b][1].append(x)
            for q in self.near[a]:
                if src[q]:
                    self.join[a] = self.join.get(a,0)|src[q][0]

    def source(self,a,b,t):
        ray = self.rays[a][b]
        if not ray or not ray[0]>>(t-1)&1:
            return None
        for x in ray[1]:
            w = t-self.table[a][x]
            if w>0 and self.bits[x]>>(w-1)&1:
                return [x,w]
        raise ArithmeticError('missing packet')

    def certificate(self,a,b,s,k):
        d = self.table[a][b]
        u = s+d-1
        l = s+2*d-3
        x = self.source(a,b,s)
        y = self.source(b,a,u)
        for q in self.near[a]:
            p = self.source(a,q,l+1)
            if p:
                break
        if not (x and y and p):
            raise ValueError('missing comparison')
        # Packet [origin,write], included at, absent at. A null has no absence test.
        return [[x,[a,s],[b,u]], [y,[b,u],[a,l+1]], [p,[a,l+1],[q,l+1]],
                [[a,l],[q,l+1],None], [[a,k],[b,k+d],None], [[b,k+d],[a,k+2*d],None]]

    def select(self,a):
        best = None
        for b,d in enumerate(self.table[a]):
            if d<2 or not self.rays[a][b] or not self.rays[b][a]:
                continue
            # Last launch k with signs at A_k and B_(k+d) and a completed return.
            last = self.T-2*d
            if last<1:
                continue
            k = (self.bits[a]&(self.bits[b]>>d)&((1<<last)-1)).bit_length()
            if k<2*d-1:
                continue
            # Align the remaining four launch requirements to l=s+2d-3.
            ok = (self.rays[a][b][0]<<(2*d-3))&(self.rays[b][a][0]<<(d-2))
            ok &= self.bits[a]&(self.join[a]>>1)&((1<<k)-1)
            if ok:
                l = (ok&-ok).bit_length()
                s = l-2*d+3
                rank = (-d,s-k,s,b)
                if not best or rank<best[0]:
                    best = rank,s,k,b
        if not best:
            return None
        _,s,k,b = best
        return entry(a,b,s,k,self.table[a][b],self.certificate(a,b,s,k))


def cap(d,span):
    # Expanding comoving metric with one constant source period only.
    r,t = 2*d-3,2*d
    def ratio(g):
        return exp(-g*span)*expm1(-g*t)/expm1(-g*r)-1 if g else t/r-1
    return brentq(ratio,0.,4.,xtol=1.e-15)


def entry(a,b,s,k,d,checks):
    return dict(origin=a,relay=b,d=d,start=s,through=s+2*d-3,later=k,
                ceiling=cap(d,k-s),checks=checks)


def check(row,D,y=None):
    for (i,w),(a,s),absent in row['checks']:
        if s-w!=D[i,a] or (y is not None and not y[w-1,i]):
            raise ValueError('unmatched packet')
        if absent:
            b,t = absent
            if t-w!=D[i,b]-1:
                raise ValueError('premature inclusion')


def matched(key,D,T):
    # Map the previously selected, sign-bearing clock triples to the same
    # send and receive labels. Ancillary packets may be ordinary commitments.
    data = json.loads((HERE/'gap_clock.json').read_bytes())['histories'][key]
    out = []
    for t in data['kept']:
        a,w,g = data['signs'][t[0]][:3]
        b = data['signs'][t[1]][0]
        s,d = w-g,int(D[a,b])
        if s<2 or d<2:
            continue
        x,y = [np.flatnonzero((D[i]==D[j]+d)&(D[j]>0)) for i,j in [(b,a),(a,b)]]
        x = [int(i) for i in x if D[a,i]<s]
        y = [int(i) for i in y if D[b,i]<s+d-1]
        if not x or not y:
            continue
        p,q = map(int,np.flatnonzero(D[a]==1)[:2])
        l = s+2*d-3
        k = w
        checks = [[[x[0],s-int(D[a,x[0]])],[a,s],[b,s+d-1]],
                  [[y[0],s+d-1-int(D[b,y[0]])],[b,s+d-1],[a,l+1]],
                  [[p,l],[a,l+1],[q,l+1]],[[a,l],[q,l+1],None],
                  [[a,k],[b,k+d],None],[[b,k+d],[a,k+2*d],None]]
        r = entry(a,b,s,k,d,checks)
        check(r,D)
        if k+2*d>T:
            raise ValueError('incomplete matched trip')
        out.append(dict(r,triple=t))
    return out


def search(key,y,D,signed=True):
    mask = y[:return_clock.STOP]!=0 if signed else np.ones_like(y,dtype=bool)
    h = Selection(D,mask,len(y))
    cases = [r for a in range(len(D)) if (r:=h.select(a))]
    for r in cases:
        check(r,D,y if signed else None)
    return cases


def run():
    doc = {}
    for key in KEYS:
        y,D,chain = archive(key)
        signs = search(key,y,D)
        broad = search(key,y,D,False)
        paired = matched(key,D,len(y))
        doc[key] = dict(last=len(y),signed=signs,all_packets=broad,matched=paired)
        print(key,len(y),flush=True)
        for group in [signs,broad,paired]:
            r = min(group,key=lambda r:r['ceiling'])
            print(len(group),r['origin'],r['relay'],r['start'],r['through'],r['later'],
                  r['ceiling'],sum(a['origin']==0 for a in group),flush=True)
    return doc


if __name__=='__main__':
    doc = run()
    (HERE/'cutoff_paths.json').write_text(json.dumps(doc,separators=(',',':'),allow_nan=False)
                                           .replace('},{','},\n{')+'\n')
