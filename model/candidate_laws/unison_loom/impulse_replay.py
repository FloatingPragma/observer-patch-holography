"""Two clock choices for the same incoming measurements. No detector outputs as inputs."""
import json
import numpy as np

from ..chime import ports
from . import connection as cn, reader, product_replay as replay, impulse_phase as phase
from .phase_records import group, HERE


def monitor(mesh,U,E,fraction,other):
    """For each incident link send an estimate at the time requested by that loop."""
    if other:
        # Duplicate the link addresses for the two sampling times and evaluate
        # each closed walk by the independent cyclic derivative.
        lookup = np.empty((mesh.corners,len(U)),int)
        walks = []
        n = 0
        for f,e,r in mesh.rings:
            idx = n+np.arange(e.size).reshape(e.shape)
            lookup[f[:,None],e] = idx
            walks.append((f,idx,r))
            n += e.size
        links = np.empty((n,5,5),complex)
        for f,e,_ in mesh.rings:
            lag = fraction[f[:,None],e].ravel()
            links[lookup[f[:,None],e].ravel()] = U[e.ravel()]@cn.drift(-lag[:,None,None]*E[e.ravel()])
        # Mesh.evaluate needs just size and oriented rings.
        from types import SimpleNamespace
        signal,parts = cn.Mesh.evaluate(SimpleNamespace(size=mesh.corners,rings=walks),links)
        force = np.zeros_like(U)
        for f,e,_ in mesh.rings:
            np.add.at(force,e,parts[lookup[f[:,None],e]])
        return cn.channels(signal),force
    # Independent product and derivative on the unrolled incidence list.
    rows = []
    owner = []
    generator = []
    n = 0
    for f,e,r in mesh.rings:
        rows.append((f,n+np.arange(e.size).reshape(e.shape),r))
        n += e.size
        owner.extend(e.ravel())
        generator.extend(fraction[f[:,None],e].ravel())
    owners = np.array(owner)
    links = U[owners]@reader.drift(-np.array(generator)[:,None,None]*E[owners])
    y,g = reader.loops_and_gradient(mesh._replace(rings=rows),links)
    total = np.zeros_like(U)
    np.add.at(total,owners,g)
    return y,total


def forecast(src,p,q=1.,delay=0.,sample='end',other=False,digits=None):
    mesh = reader.layout(src.info)
    slot,loop = phase.slots(p,q)
    lag = slot[None,:]-loop[:,None]
    if sample not in ['end','display','both'] or not 0<=delay<=1 or (sample!='end' and delay):
        raise ValueError('unknown clock')
    for f,e,_ in mesh.rings:
        if np.any(lag[f[:,None],e]<=0):
            raise ValueError('wrong clock order')
    z = src.first
    if digits is not None:
        z = np.ldexp(np.rint(np.ldexp(z,digits)),-digits)
    if other:
        layout = cn.Mesh(src.info)
        a = np.expm1(1j*z)[:,None,None]
        U = np.eye(5)+a*ports.P[mesh.port]+a.conj()*ports.Q[mesh.port]
    else:
        U = reader.pulses(ports.H[mesh.port],z)
    E = np.zeros_like(U)
    rows = []
    for gain in src.gain:
        if sample!='both':
            if other:
                loops,force = layout.evaluate(U)
                signals = cn.channels(loops)
            else:
                signals,force = reader.loops_and_gradient(mesh,U)
        if sample!='end':
            signals,g = monitor(mesh,U,E,lag,other)
            if sample=='both':
                force = g
        opening = cn.central(E)
        E = E+gain[:,None,None]*reader.Y-force/3
        rows.append((opening,cn.central(E),signals))
        if other:
            # Split the action, pre-transfer and post-transfer.
            dt = (slot*delay)[:,None,None]
            if delay:
                U = U@cn.drift(dt*(E-gain[:,None,None]*reader.Y))
            U = U@cn.drift((1-dt)*E)
        else:
            U = U@reader.drift(E-(gain*delay*slot)[:,None,None]*reader.Y)
    return tuple(np.array(a) for a in zip(*rows,strict=True))


def measure(y,a,b):
    residual,delta = (y-a).ravel(),(b-a).ravel()
    return np.array([delta.size,residual@residual/3,delta@delta/3,delta@residual/3])


def panels(d,y,ref,pred):
    out = {}
    for label,t in [('second',1),('first24',slice(24)),('later',slice(24,None)),('all',slice(None))]:
        for suffix,x in [('',slice(None)),('_home',d.local)]:
            out[label+suffix] = measure(*(a[2][t][...,x,:] for a in (y,ref,pred)))
        out[label+'_electric'] = measure(*(a[1][t] for a in (y,ref,pred)))
    return out


def designs():
    yield 'reference',{}
    for q in [1.,.999,1.001]:
        for delay in ([.001,.5,1.] if q==1. else [1.]):
            yield f'{q}/{delay}',dict(q=q,delay=delay)
        for sample in ['display','both']:
            yield f'{q}/{sample}',dict(q=q,sample=sample)
    for bits in [16,24,32]:
        yield f'bits{bits}',dict(digits=bits)


def trial(d,end=60):
    p = phase.sites(d)
    src,y = replay.record(d.key,end)
    ref = replay.predict(src,0.)
    for name,opt in designs():
        pred = forecast(src,p,**opt)
        alt = forecast(src,p,other=True,**opt)
        gap = max(float(np.max(abs(x-z))) for x,z in zip(pred,alt,strict=True))
        if gap>1.e-5:
            raise ArithmeticError((d.key,name,gap))
        if name=='reference':
            for x,z in zip(ref,pred,strict=True):
                np.testing.assert_allclose(x,z,atol=1.e-6,rtol=0)
            ref = pred
        yield name,panels(d,y,ref,pred),gap


def run():
    cache = {}
    for d in group(2):
        for name,rows,err in trial(d):
            cache.setdefault(name,{})[d.key] = (rows,err)
        print(d.key,'checked',flush=True)
    out = {}
    for name,series in cache.items():
        out[name] = dict(agreement={k:r[1] for k,r in series.items()},
            all=replay.compare([r[0] for r in series.values()]),
            shorter=replay.compare([r[0] for k,r in series.items() if k!='L2-6093']),
            each={k:replay.compare([r[0]])['all'] for k,r in series.items()})
        print(name,*[round(out[name]['all'][a].get('rival_z',0),3)
                     for a in ['second','first24','later','all_home','all']],flush=True)
    return out


if __name__=='__main__':
    (HERE/'impulse_replay.json').write_text(json.dumps(run(),allow_nan=False,indent=2)+'\n')
