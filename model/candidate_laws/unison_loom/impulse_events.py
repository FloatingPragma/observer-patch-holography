"""Run through actual appointment words in increasing slot order, one site at a time."""
import json
import numpy as np

from ..chime import ports
from . import connection as cn, reader, clock_fit, product_replay, travel
from .impulse_phase import sites, slots
from .latency import packet
from .phase_records import HERE, group


def loop(U,edges,reverse):
    """The two incident loops will send separate force messages to a contact."""
    steps = U[edges]
    steps[reverse] = cn.adj(steps[reverse])
    w = steps[0]
    for u in steps[1:]:
        w = u@w
    answer = cn.channels(w)
    messages = []
    for u,r in zip(steps,reverse,strict=True):
        after = u@w@u.conj().T
        messages.append(-after if r else w)
        w = after
    m = np.array(messages)
    m = (m-cn.adj(m))*3/len(edges)
    return answer,m-m.trace(axis1=1,axis2=2)[:,None,None]*np.eye(5)/5


def process(mesh,initial,contrast,p,q,rate):
    """Only the first contrast is prepared ahead. Each later one enters at its own site."""
    seam,corner = slots(p,q)
    order = np.argsort(np.r_[seam,corner])
    ring = {i:(a,b) for f,e,r in mesh.rings for i,a,b in zip(f,e,r,strict=True)}
    gen = ports.H[mesh.port]
    U = reader.pulses(gen,contrast[0])
    E = np.zeros_like(U)
    load = np.array(initial,dtype=int)
    hand = np.tile(reader.RESET,(mesh.n,1))
    speed_age = 7/25
    omega = rate/speed_age
    for z in contrast:
        stamp = np.zeros(mesh.n)
        visits = np.zeros(mesh.n,int)
        asked = np.zeros(mesh.n,bool)
        j = np.zeros(len(seam),int)
        force = np.zeros_like(U)
        count = np.zeros(len(seam),int)
        signal = np.empty((len(corner),4))
        opening = cn.central(E)
        for site in order:
            if site>=len(seam):
                f = site-len(seam)
                ids,rev = ring[f]
                if np.any(count[ids]<0):
                    raise ValueError('loop consulted a future appointment')
                signal[f],message = loop(U,ids,rev)
                force[ids] += message
                count[ids] += 1
                continue
            k = site
            i,h = mesh.pair[k]
            s = seam[k]
            if (count[k]!=2 or visits[i]!=mesh.slot[k,0] or visits[h]!=mesh.slot[k,1]
                    or s<=max(stamp[i],stamp[h])):
                raise ValueError('missing input')
            count[k] = -1
            a = load[i]+load[h]
            new = a//2 + (a%2 if z[k]>0 else 0)
            j[k] = new-load[i]
            load[i],load[h] = new,a-new
            hand[i,3:] *= np.exp(-1j*omega*speed_age*(s-stamp[i]))
            hand[h,3:] *= np.exp(-1j*omega*speed_age*(s-stamp[h]))
            stamp[i] = stamp[h] = s
            visits[i] += 1
            visits[h] += 1
            T = reader.pulses(gen[k:k+1],z[k:k+1])[0]
            hand[i],hand[h] = T@hand[i],T.conj().T@hand[h]
            if j[k]:
                asked[i] = asked[h] = True
                if a%2:
                    hand[i],hand[h] = U[k].conj().T@hand[h],U[k]@hand[i]
            E[k] += j[k]*cn.Y-force[k]/3
            # A message for the NEXT loop. No next gain is required.
            U[k] = U[k]@cn.drift(E[k:k+1])[0]
        if not np.all(count==-1) or not np.all(visits==3):
            raise ValueError('missing appointment')
        hand[:,3:] *= np.exp(-1j*omega*speed_age*(1-stamp[:,None]))
        i = np.flatnonzero(asked)
        prob = abs(hand[i,0]+np.where(i%2,-1j,1)*hand[i,3])**2/2
        hand[i] = reader.RESET
        yield j,opening,cn.central(E),signal,i,prob


def verify(d,q,end=60):
    p = sites(d)
    info,tape,signs,gain,*_ = packet(d.key)
    contrast = (tape['lo'][:end]-tape['hi'][:end])*np.sqrt(1/3)/2
    src,_ = product_replay.record(d.key,end)
    expected = product_replay.predict(src,0.)
    rows = clock_fit.design(info,tape['lo'][:end]-tape['hi'][:end],stop=end)
    base = clock_fit.plus(rows,travel.RATE*rows['age'])
    out,probs = [],[]
    for t,(j,a,b,y,ids,prob) in enumerate(process(d.mesh,info['initial_loads'],contrast,p,q,travel.RATE)):
        if not np.array_equal(gain[t],j) or not np.array_equal(np.flatnonzero(signs[t]),ids):
            raise ValueError('changed contact or trigger')
        out.append([float(np.max(abs(x-v[t]))) for x,v in zip((a,b,y),expected,strict=True)])
        probs.extend(prob)
    probs = np.array(probs)
    if not np.isfinite(probs).all() or np.any((probs<0)|(probs>1)):
        raise ArithmeticError('sign probability')
    delta = np.max(out,axis=0)
    error = float(max(abs(probs-base)))
    if max(error,*delta)>1.e-5:
        raise ValueError('inconsistent timing')
    plus = signs[:len(out)][signs[:len(out)]!=0]>0
    return dict(writes=len(out),contacts=len(out)*len(d.C),reports=len(out)*d.mesh.corners,
                signs=len(probs),max_error=delta.tolist(),probability_error=error,
                log_gain_vs_fair=float(np.log(2*np.where(plus,probs,1-probs)).sum()))


def run():
    answer = {}
    for d in group(2):
        answer[d.key] = {}
        for q in [1.,.999,1.001]:
            answer[d.key][str(q)] = verify(d,q)
            print(d.key,q,answer[d.key][str(q)],flush=True)
    return answer


if __name__=='__main__':
    (HERE/'impulse_events.json').write_text(json.dumps(run(),allow_nan=False,indent=2)+'\n')
