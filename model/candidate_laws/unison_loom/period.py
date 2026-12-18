"""Conditional first-write loop readings for a single port's response period."""
import json

import numpy as np

from ..chime import ports
from ..unison_dwell.read import receive
from .reader import S, layout
from .law import HERE, BOOKINGS


def contrasts(info, tape):
    mesh = layout(info)
    z = np.sqrt(S)*(tape["lo"][0]-tape["hi"][0])/2
    a = np.zeros((mesh.corners, 2),complex)
    b = a.copy()
    t = np.zeros(mesh.corners)
    for corners,ids,back in mesh.rings:
        # Vary only the last turn in the conditional mean of each ring.
        # The earlier turns use the actual contrasts on its other edges.
        w = np.eye(5)
        for e,r in zip(ids[:,:-1].T,back[:,:-1].T,strict=True):
            p = mesh.port[e]
            angle = np.where(r,-z[e],z[e])
            u = np.expm1(1j*angle)[:,None,None]
            w = (np.eye(5)+u*ports.P[p]+u.conj()*ports.Q[p])@w
        e = ids[:,-1]
        t[corners] = np.where(back[:,-1],-z[e],z[e])
        p = mesh.port[e]
        for k, (v, sl) in enumerate(((ports.P, slice(3)), (ports.Q,slice(3,5)))):
            b[corners,k] = (v[p]@w).trace(axis1=1,axis2=2)
            a[corners,k] = w[:,sl,sl].trace(axis1=1,axis2=2)-b[corners,k]
    return a,b,t


def trial(info,tape):
    a,b,t = contrasts(info,tape)
    y = tape["rate"][0,:,::2]+1j*tape["rate"][0,:,1::2]

    def prediction(scale,offset=0):
        return a+b*np.exp(1j*(t*scale+offset)[:,None]*np.array([1,-1]))

    nominal = prediction(1)
    scores = {}
    for m in (-1,0,1/6,1/3,1/2,2,3,6,'half_turn','full_turn'):
        alt = prediction(m) if isinstance(m,(int,float)) else prediction(1,np.pi if m=='half_turn' else 2*np.pi)
        gap = nominal-alt
        expected = S*np.sum(abs(gap)**2)/2
        scores[str(m)] = np.array([expected+S*np.vdot(gap,y-nominal).real,expected])
    return scores, len(y), float(abs(b).min())


def run():
    out = {}
    for level in (1,2):
        data = []
        for l,s in BOOKINGS:
            if l==level:
                info,tape,_,_ = receive(HERE/'records'/f'L{l}-{s}')
                data.append(trial(info,tape))
        scores = {k:np.sum([d[0][k] for d in data],axis=0).tolist() for k in data[0][0]}
        out[str(level)] = dict(count=sum(d[1] for d in data), least_amplitude=min(d[2] for d in data),
                               gains=scores)
    return out


if __name__=="__main__":
    out = run()
    (HERE/"period.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print(out)
