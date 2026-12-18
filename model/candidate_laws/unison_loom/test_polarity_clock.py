"""Check the kinetic contrast and the response of the travelling hands."""
from itertools import product
import json
import numpy as np

from ..chime import ports, sphere
from . import reader, connection as cn, polarity_clock as pc
from .law import HERE


def report():
    return json.loads((HERE/'polarity_clock.json').read_bytes())


def test_finite_decision():
    p = np.linspace(.04,.87,10)
    q = p[::-1]/2
    choices = np.array(list(product([0,1],repeat=len(p))))
    a,b = [np.prod(np.where(choices,r,1-r),axis=1) for r in [p,q]]
    value = np.maximum(a,b).sum()/2
    lo,hi = pc.decision(p,q,step=.001)
    assert lo<=value<=hi and hi-lo<=.005
    assert pc.decision(p,p)[1]==.5


def test_source_from_matrix_norms():
    R = pc.region.Region('L2-6093')
    d = R.d
    h = 4
    mesh = cn.Mesh(R.info)
    src,_ = pc.product_replay.record(d.key,2)
    z = np.expm1(1j*src.first)[:,None,None]
    U = np.eye(5)+z*ports.P[d.mesh.port]+z.conj()*ports.Q[d.mesh.port]
    U,E = mesh.step(U,np.zeros_like(U),d.gains[0])
    _,base = mesh.step(U,E,np.zeros_like(d.gains[1]))
    _,edges,law = R.count(h)
    C = d.C[edges][:,R.faces[h]]
    j = d.gains[1,edges]
    def norm(v):
        return np.sum(abs(base[edges]+v[:,None,None]*cn.Y)**2)/10
    total = weight = 0
    for v,w in law.items():
        if np.array_equal(v@C,j@C):
            total += w*(norm(j)-norm(np.array(v)))
            weight += w
    k,s,_,_ = pc.contrast(R,h,cn.central(base))
    assert k==3 and abs(total/weight-s)<2.e-14
    observed = next(r for r in report()[d.key] if r['home']==h)
    assert abs(s-observed['energy'])<2.e-14
    assert observed['read']==dict(write=119,end=7,age=119,stay=False,plus=True)


def test_direct_phase_shift():
    # Apply the extra phase to the actual incoming hand before any
    # exchange. Read the endpoint, with no span or carrier formula.
    doc = report()
    log = np.zeros(3)
    count = 0
    for key,rows in doc.items():
        if not key.startswith('L2-'):
            continue
        info,tape,signs,gains,*_ = pc.packet(key)
        mesh,M = reader.layout(info),cn.Mesh(info)
        code = sphere._codes(info).reshape(mesh.n,-1,3).astype(int)
        z = np.zeros(mesh.n)
        for row in rows:
            z[row['home']] = row['energy']
        edges = mesh.pair[:,0]
        hands = [np.tile(reader.RESET,(mesh.n,1)) for _ in log]
        for t in range(min(info['passes'],60)):
            diff = tape['lo'][t]-tape['hi'][t]
            pulse = np.expm1(1j*np.sqrt(cn.S)*diff/2)[:,None,None]
            turn = np.eye(5)+pulse*ports.P[mesh.port]+pulse.conj()*ports.Q[mesh.port]
            if t==0:
                U,E = turn.copy(),np.zeros_like(turn)
            word = code[edges,t,mesh.slot[:,0]]
            exchange = (gains[t]!=0)&(abs(word//27-word//9%3)==1)
            ask = signs[t]!=0
            for j,(psi,amount) in enumerate(zip(hands,[0,1,-1],strict=True)):
                phase = np.pi/6-doc['phase']+(amount*z if t==2 else 0.)
                psi[:,3:] *= np.exp(1j*phase).reshape(-1,1)
                prob = reader.hands(mesh,psi,turn,U,exchange,ask,True)
                log[j] += np.log(np.where(signs[t,ask]>0,prob,1-prob)).sum()
            U,E = M.step(U,E,gains[t])
        count += sum(1 for row in rows if row['read'] and row['read']['write']<=60)
    d = doc['L2']['through60']
    assert d['n']==count==126 and doc['L2']['all']['n']==132
    for j,k in enumerate(['delay','advance'],1):
        assert abs(log[j]-log[0]-d['cases'][k]['nats'])<1.e-5
    assert d['cases']['delay']['all_upper']<.546
    assert d['cases']['stop']['nats']<-8
