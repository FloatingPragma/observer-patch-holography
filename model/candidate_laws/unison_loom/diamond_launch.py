"""Check repeated arrival times by recommitting one observed sign at a time."""
import json

import numpy as np

from ..unison.versions import THETA,hashes
from . import clock_fit as cf,journal_range,diamond_lags,diamond_sky
from .diamonds import order
from .latency import packet
from .remote_trips import HERE,KEYS


def first(w,i,sign,parents,payload,roots,*,target=None):
    n=len(parents)
    lag=np.full(n,-1,dtype=int)
    curr=roots[w-1]
    for t in range(w,w+27):
        item=payload[t-1].copy()
        if t==w:
            if int(item[i,-1])!=sign%256 or not sign:
                raise ValueError('not the selected measurement')
            item[i,-1]=(-sign)%256
        curr=hashes(curr[parents],item)
        changed=np.any(curr!=roots[t],axis=1)
        if np.any((lag>=0)&~changed):
            raise ValueError('lost a changed comparison')
        lag[changed&(lag<0)]=t-w
        if changed.all() or (target is not None and changed[target]):
            return lag
    raise ValueError('no complete comparison')


def run(key):
    info,tape,y,*_ = packet(key)
    book=json.loads((HERE/'manifest.json').read_bytes())
    parents,payload,roots=journal_range.active_chain(info,tape,y,book[key]['receipts'][0]['active_sha256'])
    rows=cf.observations(key,book,stop=14)
    p=np.zeros_like(y,dtype=float)
    p[rows['write']-1,rows['end']]=cf.plus(rows,rows['age']*THETA)
    # Establish the forecast before comparing the two launches.
    d=order(key)[1]['parents']
    np.fill_diagonal(d,0)
    anchors=diamond_sky.ANCHORS
    _,sites,diam=diamond_lags.recover(d[anchors])
    candidates=np.flatnonzero((y[0]!=0)&(y[13]!=0))
    checks=[]
    for i in candidates:
        for w in (1,14):
            if not 0<p[w-1,i]<1:
                raise ValueError('no alternative')
            lags=first(w,i,int(y[w-1,i]),parents,payload,roots)
            if not np.array_equal(lags,d[i]):
                raise ValueError('different arrival')
        checks.append(dict(home=int(i),signs=y[[0,13],i].tolist(),lags=lags.tolist()))
    held=np.setdiff1d(np.arange(y.shape[1]),anchors)
    launches=np.setdiff1d(candidates,anchors)
    pairs=np.array([(i,j) for i in launches for j in held if j!=i]).T
    i,j=pairs
    arc=diam/np.pi*np.arccos(np.clip((sites[i]*sites[j]).sum(1),-1.,1.))
    return checks,arc,d[i,j]


def read():
    records={}
    arcs=[]
    times=[]
    for k in KEYS:
        records[k],a,t=run(k)
        arcs.append(a)
        times.append(t)
    scale=json.loads((HERE/'diamond_lags.json').read_bytes())['repeat']
    g=np.log(11/9)/13
    results={}
    for name,rate in [('steady',0.),('growing',g),('contracting',-g)]:
        results[name]=[diamond_lags.trial(np.concatenate(arcs)*scale[name]['scale'],
                        np.concatenate(times),rate,start) for start in (0,13)]
    return dict(records=records,n=sum(map(len,times)),calibrated=results)


if __name__=='__main__':
    doc=read()
    (HERE/'diamond_launch.json').write_text(json.dumps(doc,allow_nan=False)+'\n')
    print(doc['n'],doc['calibrated'])
