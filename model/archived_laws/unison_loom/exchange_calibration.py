"""Enclose the analyser coefficients from the recorded pulses and load tuples."""
from concurrent.futures import ProcessPoolExecutor
import json

from flint import acb,acb_mat,arb,ctx
import numpy as np

from . import local_rate_rank as rank, travel
from .travel import HERE,KEYS
from .latency import packet

BITS = 704
PAD = 1.e-6


def advance(m,U,E,gain,I,Y):
    force = [acb_mat(5,5) for _ in U]
    for _,ids,sgn,steps in rank.rings(m,U):
        prefix = [I]
        for x in steps:
            prefix.append(x*prefix[-1])
        suffix = I
        for k in reversed(range(len(ids))):
            tail = prefix[k]*suffix
            v = -steps[k]*tail if sgn[k] else tail*steps[k]
            force[ids[k]] += (rank.adj(v)-v)*(arb(1)/len(ids))
            suffix = suffix*steps[k]
    for e,v in enumerate(force):
        E[e] += Y*int(gain[e])+v-I*(v.trace()/5)
        U[e] = U[e]*(E[e]/3).exp()


def enclose(key,limit=52):
    info,tape,signs,j,*_ = packet(key)
    d = travel.prep(key)[-1]
    m = rank.lr.reader.layout(info)
    words = travel.cf.sphere._codes(info).reshape(m.n,-1,3).astype(int)
    left,slot = m.pair[:,0],m.slot[:,0]
    T = min(limit,len(j))
    with ctx.workprec(BITS):
        I = rank.support.eye(5)
        Y = acb_mat(5,5)
        for i in range(5):
            Y[i,i] = acb(0,1)/3 if i<3 else -acb(0,1)/2
        ref = acb_mat([[int(i in [0,3])/arb(2).sqrt()] for i in range(5)])
        hands = [ref]*m.n
        H = {p:rank.support.generator(p) for p in set(m.port)}
        H2 = {p:v*v for p,v in H.items()}
        E = [acb_mat(5,5) for _ in m.port]
        errors = []
        for t in range(T):
            turns = []
            for e,p in enumerate(m.port):
                a,b = (arb(float(tape[k][t,e])) for k in ('lo','hi'))
                x = (a-b)/(2*arb(3).sqrt())
                turns.append(I+H[p]*acb(0,x.sin())+H2[p]*(x.cos()-1))
            if not t:
                U = list(turns)
            code = words[left,t,slot]
            move = (j[t]!=0)&((code//27+code//9%3)%2==1)
            for stage in m.visits:
                for e in stage:
                    a,b = m.pair[e]
                    u,v = turns[e]*hands[a],rank.adj(turns[e])*hands[b]
                    if move[e]:
                        u,v = rank.adj(U[e])*v,U[e]*u
                    hands[a],hands[b] = u,v
            for h in np.flatnonzero(signs[t]):
                x = hands[h][0,0]
                y = hands[h][3,0]*(acb(0,-1) if h%2 else 1)
                row = d[len(errors)]
                if row['end']!=h or row['write']!=t+1:
                    raise ArithmeticError('wrong trigger')
                z = x.conjugate()*y
                off = (abs(x)**2+abs(y)**2)/2
                error = abs(z-acb(complex(row['cross'])))+abs(off-arb(float(row['offset'])))
                if not error<PAD:
                    raise ArithmeticError((key,t,h,error))
                errors.append(float(error.upper()))
                hands[h] = ref
            if t<T-1:
                advance(m,U,E,j[t],I,Y)
            if t%10==0:
                print(key,t+1,len(errors),max(errors),flush=True)
    return dict(count=len(errors),through=T,error=max(errors))


if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=4) as pool:
        results = dict(zip(KEYS,pool.map(enclose,KEYS),strict=True))
    (HERE/'exchange_calibration.json').write_text(json.dumps(results,indent=2)+'\n')
