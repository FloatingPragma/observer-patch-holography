"""Known receipt on parents, absence even on the wider possible contact order."""
import json

import numpy as np

from . import cutoff_paths as cp,cutoff_clock as cc,cutoff_replay as cr,order_rate
from .cutoff_paths import HERE,KEYS,clock_fit,return_clock


def wider(key):
    info = cp.receive(HERE/'records'/key)[0]
    W = order_rate.delays(info,order_rate.Visits(key),True)
    if not np.array_equal(W,order_rate.delays(info,order_rate.Visits(key,True),True)):
        raise ValueError('interleaving changed the order')
    return np.maximum(W,1)


def select(D,W,mask,T):
    bits = [int.from_bytes(q.tobytes(),'little')
            for q in np.packbits(mask.T,axis=1,bitorder='little')]
    nb = [np.flatnonzero(r==1).tolist() for r in D]
    w = W.tolist()
    out = []
    for a,near in enumerate(nb):
        # A sign one write before any neighbour sign P. Q is a different neighbour.
        local = bits[a]&((bits[near[0]]|bits[near[1]]|bits[near[2]])>>1)
        if not local:
            continue
        rank = None
        for b,d in enumerate(D[a].tolist()):
            if d<2 or T-2*d<1:
                continue
            k = (bits[a]&(bits[b]>>d)&((1<<(T-2*d))-1)).bit_length()
            if not k:
                continue
            ok = local&((1<<k)-1)
            for x in near:
                for y in nb[b]:
                    h,j = w[x][b]-2,w[y][a]-2
                    span = h+j-2
                    if span<1 or (rank and span < -rank[0]):
                        continue
                    # X at s-1 reaches A_s but misses B_u. Y at u-1 misses A_v.
                    # P at v-1 reaches A_v but misses Q_(v-1).
                    arms = bits[y]&((1<<(T-1))-1)
                    y_bits = arms<<(j-1) if j>=1 else arms>>(1-j)
                    possible = ok&(bits[x]<<(span+1))&y_bits
                    if possible:
                        l = (possible&-possible).bit_length()
                        s = l-span
                        cand = (-span,s-k,s,b,x,y)
                        if rank is None or cand<rank:
                            rank = cand
                            saved = b,d,x,y,k,s,l,s+h,l+2
        if rank is not None:
            b,d,x,y,k,s,l,u,v = saved
            p = next(p for p in near if bits[p]>>l&1)
            q = next(q for q in near if q!=p)
            checks = [[[x,s-1],[a,s],[b,u]],[[y,u-1],[b,u],[a,v]],
                      [[p,v-1],[a,v],[q,v-1]],[[a,l],[q,v-1],None],
                      [[a,k],[b,k+d],None],[[b,k+d],[a,k+2*d],None]]
            for (i,t),(m,h),miss in checks:
                if not mask[t-1,i] or h-t!=D[i,m] or (miss and miss[1]-t>=W[i,miss[0]]):
                    raise ValueError('bad timing comparison')
            out.append(dict(origin=a,relay=b,d=d,start=s,through=l,later=k,checks=checks))
    return out


def verify(rows,D,chain,signs):
    # An absence on the wider order need not be the final parent absence.
    # Recompute the first affected parent commitment for every target.
    calls = {}
    for r in rows:
        for (i,t),hit,miss in r['checks']:
            for ev in (hit,miss):
                if ev:
                    b,s = ev
                    if (s-t>=D[i,b])!=(ev is hit):
                        raise ValueError('bad parent comparison')
                    calls.setdefault((i,t),{})[b] = t+int(D[i,b])
    for (i,t),d in calls.items():
        cr.change(i,t,int(signs[t-1,i]),d,chain)
    return len(calls)


def run():
    theta = json.loads((HERE/'modular_clock.json').read_bytes())['L1']['best']['phase']
    result = {}
    samples = {k:{} for k in ['signed','all_packets']}
    for key in KEYS:
        y,D,chain = cp.archive(key)
        W = wider(key)
        if select(D,np.ones_like(W),np.ones_like(y),len(y)):
            raise ValueError('universal channel left a comparison')
        signed = select(D,W,y[:return_clock.STOP]!=0,len(y))
        broad = select(D,W,np.ones_like(y,dtype=bool),len(y))
        n = verify(signed,D,chain,y)
        result[key] = dict(signed=signed,all_packets=broad,launches=n,
                           widest=int(W.max()),asymmetric=int((W!=W.T).sum()))
        data = return_clock.read(key,theta)[0]
        for mode in samples:
            samples[mode][key] = cc.select(data,result[key][mode])
        print(key,n,len(signed),len(broad),max([r['through']-r['start'] for r in signed],default=0),
              sum(r['origin']==0 for r in signed),flush=True)
    summary = {}
    for mode,parts in samples.items():
        panels = dict(all=parts,zero={k:d[d['origin']==0] for k,d in parts.items()},
                      unmoved={k:d[d['stay']] for k,d in parts.items()},
                      short={k:d[d['write']<=24] for k,d in parts.items()},
                      omit={k:d for k,d in parts.items() if k!=KEYS[0]})
        scores = {k:cc.scores(d,theta) for k,d in panels.items()}
        scores.update(oriented=cc.scores(parts,theta,mirror=False),slack=cc.scores(parts,theta,slack=.01))
        for k,v in scores.items():
            print(mode,k,v['n'],v['histories'],np.round([v['separate'],v['lower']],3),v['min_exceptions'])
        summary[mode] = dict(scores=scores,rows={k:cc.readings(d) for k,d in parts.items()})
    return dict(theta=theta,cases=result,summary=summary)


if __name__=='__main__':
    doc = run()
    (HERE/'cutoff_channels.json').write_text(json.dumps(doc,separators=(',',':'),allow_nan=False)
                                               .replace('},{','},\n{')+'\n')
