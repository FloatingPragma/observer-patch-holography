"""Detect off-site opening information at old corners without using their shared seams."""
import json

import numpy as np
from scipy.special import ndtr, ndtri

from ..chime import sphere
from . import reader
from .field_tag import predict
from .latency import packet
from .law import HERE, BOOKINGS

BITS = np.arange(32)[:,None] >> np.arange(5) & 1


def settings(info,mesh,z):
    # The previous subdivision is the first (N/8 + 2) entries in the delivered corner order.
    listeners = np.arange(len(info['faces'])//8+2)
    near = np.zeros(len(z),bool)
    for co,ids,_ in mesh.rings:
        near[ids[co<len(listeners)]] = True
    words = sphere._codes(info).reshape(mesh.n,-1,3)
    code = words[mesh.pair[:,0],0,mesh.slot[:,0]]
    even = (code//27+code//9%3)%2==0
    return listeners,~near,even


def panels(z,keep,kind):
    """Generate the orbit in a canonical order, returning the answer separately."""
    ids = np.flatnonzero(keep)
    if len(ids)<5 or np.any(z[ids]==0):
        raise ValueError('missing assignments')
    group = np.arange(len(ids)) % 5
    copies = np.tile(z,(32,1))
    if kind=='sign':
        bits = (z[ids]>0).astype(int)
        magnitude = np.abs(z[ids])
    elif kind=='fold':
        # Quantize the remainder only. This gives a finite setting common to both bit values.
        u = 2*ndtr(abs(z[ids]))-1
        if np.any(u>=1):
            raise ValueError('unresolved tail')
        bits = np.floor(2*u).astype(int)
        step = 2.**-32
        w = (np.floor((u-.5*bits)/step)+.5)*step
    else:
        raise ValueError(kind)
    answer = int(bits[:5]@(1<<np.arange(5)))
    labels = BITS[:,group]^bits^bits[group]
    if kind=='sign':
        copies[:,ids] = (2*labels-1)*magnitude
    else:
        copies[:,ids] = np.sign(z[ids])*ndtri((1+w+.5*labels)/2)
    return copies,answer


def trial(key,stop=6):
    info,tape,_,j,*_ = packet(key)
    mesh = reader.layout(info)
    z = np.sqrt(reader.S)*(tape['lo'][0]-tape['hi'][0])/2
    target,remote,even = settings(info,mesh,z)
    if len(j)<stop:
        raise ValueError('incomplete window')
    base = predict(mesh,z,j[:stop])[:,target]
    measured = tape['rate'][:stop,target]
    out = {}
    for kind,keep in [('sign',remote & even),('fold',remote)]:
        copies,truth = panels(z,keep,kind)
        forecast = np.stack([predict(mesh,c,j[:stop])[:,target] for c in copies])
        if np.any(forecast[:,0]!=base[0]):
            raise ValueError('early leak')
        # No force leaves each link local. Test the most different word against the original.
        for c in [copies[truth],copies[truth^31]]:
            if np.any(predict(mesh,c,j[:stop],force=False)[:,target]!=
                      predict(mesh,z,j[:stop],force=False)[:,target]):
                raise ValueError('disconnected control')
        score = -reader.S/2*np.sum((forecast-measured)**2,axis=(2,3))
        # Cumulative scores relative to word zero, including the tied first write.
        difference = (score-score[:1]).cumsum(axis=1)
        power = reader.S/2*np.sum((forecast-forecast[truth])**2,axis=(2,3))
        out[kind] = dict(truth=truth,settings=len(copies),hidden=int(keep.sum()),
                         corners=len(target),scores=difference.T.tolist(),
                         divergence=power.mean(axis=0).cumsum().tolist(),
                         rounding=float(np.max(abs(forecast[truth]-base))))
    return out


def run():
    data = {f'L{l}-{s}':trial(f'L{l}-{s}') for l,s in BOOKINGS}
    totals = {}
    for cohort in ['L1','L2','shorter']:
        rows = [d for k,d in data.items() if k.startswith(cohort)
                or (cohort=='shorter' and k.startswith('L2') and k!='L2-6093')]
        totals[cohort] = {}
        for kind in rows[0]:
            trials = [d[kind] for d in rows]
            series = []
            for t in range(6):
                scores = np.array([p['scores'][t] for p in trials])
                # Keep a canonical representative and count any near-ties in the upper tail.
                truth = [p['truth'] for p in trials]
                values = np.array([0.])
                threshold = 0.
                for k,v in zip(scores,truth,strict=True):
                    values = (values[:,None]+k).ravel()
                    threshold += k[v]
                tail = int(np.sum(values>=threshold-1.e-8))
                series.append(dict(through=t+1,upper=tail/len(values),tail=tail,total=len(values),
                                   spread=sum(p['divergence'][t] for p in trials),
                                   winners=[int(np.argmax(v)) if np.ptp(v)>1.e-8 else None
                                            for v in scores]))
            totals[cohort][kind] = series
    return dict(scores=totals,observations=data)


if __name__=='__main__':
    result = run()
    (HERE/'first_reply.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    for cohort,x in result['scores'].items():
        for k,rows in x.items():
            print(cohort,k,[(round(v['upper'],7),round(v['spread'],3)) for v in rows])
