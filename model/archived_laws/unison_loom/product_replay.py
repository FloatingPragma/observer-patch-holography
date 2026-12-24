"""Which clock changes can the complete Loom response discriminate?"""
from dataclasses import dataclass
import json

import numpy as np
from scipy.stats import chi2,norm

from ..chime import ports
from . import connection as cn, reader
from .latency import packet
from .law import HERE, BOOKINGS

RATES = [0.]+[sign*g for g in (1.e-4,1.e-6,1.e-8) for sign in (1,-1)]


@dataclass
class Source:
    info: dict
    first: np.ndarray
    gain: np.ndarray


def record(key,end=60):
    info,tape,_,j,o,c,_,_ = packet(key)
    z = np.sqrt(1/3)*(tape['lo'][0]-tape['hi'][0])/2
    return Source(info,z,j[:end]),(o[:end],c[:end],tape['rate'][:end])


def rates(n,g,share,anchor=0.,offset=0.):
    # share = +1 holds the drift fixed, -1 holds the kick fixed.
    delta = -g*(np.arange(n)-anchor)
    return np.exp(offset+(1+share)*delta)/3,np.exp(offset+(1-share)*delta)/3


def predict(data,g,share=0.,anchor=0.,offset=0.,other=False,digits=None):
    mesh = reader.layout(data.info)
    z = data.first
    if digits is not None:
        z = np.ldexp(np.rint(np.ldexp(z,digits)),-digits)
    if other:
        layout = cn.Mesh(data.info)
        a = np.expm1(1j*z)[:,None,None]
        U = np.eye(5)+a*ports.P[mesh.port]+a.conj()*ports.Q[mesh.port]
    else:
        U = reader.pulses(ports.H[mesh.port],z)
    E = np.zeros_like(U)
    opening,closing,loops = [],[],[]
    b,d = rates(len(data.gain),g,share,anchor,offset)
    for gain,k,t in zip(data.gain,b,d,strict=True):
        if other:
            rings,force = layout.evaluate(U)
            signals = cn.channels(rings)
        else:
            signals,force = reader.loops_and_gradient(mesh,U)
        loops.append(signals)
        opening.append(cn.central(E))
        E = E+gain[:,None,None]*reader.Y-k*force
        closing.append(cn.central(E))
        turn = cn.drift((3*t)*E) if other else reader.drift((3*t)*E)
        U = U@turn
    return tuple(np.array(y) for y in (opening,closing,loops))


def parts(src,observed,ref,pred):
    home = np.flatnonzero((reader.layout(src.info).pair==0).any(axis=1))
    corners = src.info['faces'][0]
    assert len(home)==len(corners)==3
    out = {}
    for group,tx,local in [('first24',slice(24),False),('later',slice(24,None),False),
                           ('all',slice(None),False),('home',slice(None),True)]:
        values = []
        for j,(y,a,b) in enumerate(zip(observed,ref,pred,strict=True)):
            addr = slice(None) if not local else (home if j<2 else corners)
            e = (y[tx,addr]-a[tx,addr]).ravel()
            delta = (b[tx,addr]-a[tx,addr]).ravel()
            values.append([e.size,e@e/3,delta@delta/3,delta@e/3])
        out[group] = np.sum(values,axis=0)
    return out


def compare(groups):
    out = {}
    for label in groups[0]:
        n,r,d2,dot = sum(g[label] for g in groups)
        if n==0:
            continue
        if d2==0:
            out[label] = dict(n=int(n),error=r,upper=float(chi2.sf(r,n)))
        else:
            out[label] = dict(n=int(n),distance=np.sqrt(d2),
                              nats=d2/2-dot,nominal_z=dot/np.sqrt(d2),
                              rival_z=(d2-dot)/np.sqrt(d2),
                              rival_upper=norm.sf((d2-dot)/np.sqrt(d2)),
                              best_accuracy=norm.cdf(np.sqrt(d2)/2))
    return out


def designs():
    yield 'reference',dict(g=0.)
    for g in RATES[1:]:
        for share in [-1,0,1]:
            yield f'{g:g}/{share}',dict(g=g,share=share)
        yield f'{g:g}/mid',dict(g=g,anchor=11.5)
    for k in [16,24,32]:
        yield f'bits{k}',dict(g=0.,digits=k)
    for k in [1.e-4,1.e-6,1.e-8]:
        yield f'fixed{k:g}',dict(g=0.,offset=k)


def run():
    archive = {f'L{l}-{b}':record(f'L{l}-{b}') for l,b in BOOKINGS}
    ref = {k:predict(d,0.) for k,(d,_) in archive.items()}
    out = {}
    for name,params in designs():
        rows,err = {},{}
        for key,(src,observed) in archive.items():
            forecast = predict(src,**params) if name!='reference' else ref[key]
            other = predict(src,other=True,**params)
            err[key] = float(max(np.max(abs(a-b)) for a,b in zip(forecast,other,strict=True)))
            if err[key]>1.e-5:
                raise ValueError((key,name,err[key]))
            rows[key] = parts(src,observed,ref[key],forecast)
        entry = dict(check=err)
        for group in ['L1','L2','shorter']:
            selected = [x for k,x in rows.items() if k.startswith(group)
                        or (group=='shorter' and k.startswith('L2') and k!='L2-6093')]
            entry[group] = compare(selected)
        entry['individual'] = {k:compare([v])['all'] for k,v in rows.items()}
        out[name] = entry
        print(name, *(round(res.get('rival_z',res.get('upper')),3)
                      for res in entry['L2'].values()),flush=True)
    return out


if __name__=='__main__':
    (HERE/'product_replay.json').write_text(json.dumps(run(),indent=2,allow_nan=False)+'\n')
