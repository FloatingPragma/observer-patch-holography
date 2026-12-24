"""Which current signs cannot reach a given home by contacts and imports alone?"""
import json
import numpy as np

from . import phase_copies, polarity as pol
from .phase_records import HERE,read
from .law import BOOKINGS
from .cutoff_paths import archive


def reach(d):
    m = d.mesh
    # Row e is the forward influence of the comparison sign at e.
    marked = np.zeros((len(m.pair),m.n),bool)
    possible = np.zeros_like(d.C,dtype=bool)
    for ids in m.visits:
        i,j = m.pair[ids].T
        marked[ids,i] = marked[ids,j] = True
        changed = marked[:,i]|marked[:,j]
        marked[:,i] = marked[:,j] = changed
        possible |= changed@(d.C[ids]!=0)
    launch = marked.copy()
    imported = launch@phase_copies.holders(m)[1]
    for ids in m.visits:
        i,j = m.pair[ids].T
        marked[:,i] = marked[:,j] = marked[:,i]|marked[:,j]
    return possible,launch,imported,marked


def flags(a):
    return int(np.any(a==0))+2*int(np.any(a==2))


def example(k,e,t,h):
    d = read(k)
    info = pol.packet(k)[0]
    d.local = np.array(info["faces"][h])
    m = d.mesh
    _,dist,_ = archive(k)
    support,launch,imported,after = reach(d)
    if imported[e,h] or after[e,h]:
        raise ValueError('source visible by a competing route')
    paths = []
    for sign in [False,True]:
        offer = d.offers[t].copy()
        offer[e] = sign
        stock,j = pol.phase_choice.allocate(m,d.stock[t],offer[None])
        out,later = pol.phase_choice.allocate(m,stock[0],d.offers[t+1:t+2])
        if [flags(stock),flags(out)]!=info['stop_flags'][t+1:t+3]:
            raise ValueError('consent leak')
        paths.append((stock[0],j[0],out[0],later[0]))
    actual = paths[int(d.offers[t,e])]
    if t+2>=len(d.stock):
        raise ValueError("missing confirmation")
    for a,b in zip(actual,(d.stock[t+1],d.gains[t],d.stock[t+2],d.gains[t+1]),strict=True):
        np.testing.assert_array_equal(a,b)
    delta = paths[1][1]-paths[0][1]
    n = (delta@d.C[:,d.local]).astype(int)
    return dict(key=k,home=h,edge=e,endpoints=m.pair[e].tolist(),chosen=int(d.offers[t,e]),
                clock=t+1,first_import=int(t+1+min(dist[h,m.pair[e]])),
                earliest_affected_import=int(t+1+min(dist[h,launch[e]])),reports=d.local.tolist(),
                support=support[e,d.local].tolist(),launch_homes=np.flatnonzero(launch[e]).tolist(),
                next_homes=np.flatnonzero(after[e]).tolist(),flags=info['stop_flags'][t+1:t+3],
                gains=[int(y[1][e]) for y in paths],n=n.tolist(),cost=int(delta@delta),
                changed=np.flatnonzero(delta).tolist())


def doubles(d,faces,tally,route):
    e,h = np.nonzero((tally==2)&route)
    mask = np.eye(len(d.C),dtype=bool)[e]
    records = []
    flags0 = pol.packet(d.key)[0]['stop_flags']
    for t in range(1,len(d.gains)-1):
        stock,alt = pol.phase_choice.allocate(d.mesh,d.stock[t],d.offers[t]^mask)
        n = ((alt-d.gains[t])@d.C)[np.arange(len(e))[:,None],faces[h]]
        for i in np.flatnonzero((n!=0).sum(1)==2):
            after,_ = pol.phase_choice.allocate(d.mesh,stock[i],d.offers[t+1:t+2])
            if flags(stock[i])==3 and flags(after[0])==flags0[t+2]:
                records.append(example(d.key,int(e[i]),t,int(h[i])))
    return records


def run():
    out,all_rows = {},[]
    for l,s in BOOKINGS:
        k = f'L{l}-{s}'
        d = read(k)
        possible,_,a,b = reach(d)
        faces = np.array(pol.packet(k)[0]['faces'])
        tally = possible[:,faces].sum(2)
        route = ~(a|b)
        out[k] = np.bincount(tally[route],minlength=4).tolist()
        all_rows.extend(doubles(d,faces,tally,route))
    return dict(schedules=out,example=example('L2-6093',66,1,0),two=all_rows)


if __name__=='__main__':
    answer = run()
    print(answer)
    (HERE/'polarity_hidden.json').write_text(json.dumps(answer,indent=2)+'\n')
