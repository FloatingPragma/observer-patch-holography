"""Opening, source, and independent hand and position forecasts for Tide."""
import json
from pathlib import Path

import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.special import expit

from ..unison import versions
from ..unison.round_screen import geometry, law as arc, receive
from ..unison_dwell import read as common
from ..unison_dwell.boundary import observations
from .law import BOOKINGS, HERE

GRID = np.arange(21)/10


def exposure(log, c):
    """Independent stochastic-matrix reconstruction using the delivered opening."""
    q = len(c.area)
    initial = np.asarray(log['initial_loads'])-1.
    F = np.zeros((q,len(initial)))
    F[np.asarray(log['faces']),np.arange(len(initial))[:,None]] = 1.
    F /= F.sum(axis=1,keepdims=True)
    W = np.eye(q)
    i,j = c.edges.T
    W[i,j] = W[j,i] = 1
    W /= W.sum(axis=1,keepdims=True)
    current = F@np.stack([(7*initial**2-2)/np.sqrt(10),initial*np.sqrt(7/2)],axis=1)
    values = []
    for _ in range(log['passes']):
        values.append(current)
        current = W@current
    return np.array(values).reshape(-1,q,2)


def hands(signs, factors):
    if factors.shape!=signs.shape:
        raise ValueError("wrong hand mask")
    out = []
    phase = np.zeros(signs.shape[1])
    odds = np.arange(len(phase))%2
    for row,obs in zip(factors,signs):
        phase += versions.THETA*row
        ask = obs!=0
        angle = phase[ask]/2+odds[ask]*np.pi/4+(1-obs[ask])*np.pi/4
        p = np.cos(angle)**2
        if np.any(p<=0):
            raise ArithmeticError('exact zero probability')
        out.append(float(np.log(p).sum()))
        phase[ask] = 0
    return np.array(out)


def field(c,G,m2,positions,rate,drive,d,*,pin='fixed',keep='position'):
    """Normal density in position-estimate and rate coordinates. All recoils kept."""
    if keep not in ('position','rate','joint') or pin not in ('fixed','weighted','free','matched'):
        raise ValueError('unknown meter')
    L,C,xo,xc = positions
    q = len(L)
    h,s = arc.H,arc.S
    I = np.eye(q)
    recoil = (s/4)*L
    mean = np.zeros(2*q)
    cov = 1.5*np.eye(2*q)
    X,P = slice(0,q),slice(q,2*q)
    def observe(block,reading,noise):
        residual = reading-mean[block]
        R = cho_factor(cov[block,block]+noise,lower=True)
        B = cov[block].copy()
        gain = cho_solve(R,B).T
        mean[:] += gain@residual
        cov[:] -= gain@B
        return (-np.log(R[0].diagonal()).sum()-
                (residual@cho_solve(R,residual)+q*np.log(2*np.pi))/2)
    def step(target,source,op,Q):
        mean[target] += op@mean[source]
        cov[target,:] += op@cov[source,:]
        cov[:,target] += cov[:,source]@op.T
        cov[target,target] += Q
    scores = []
    for j,share in enumerate(d):
        pairs = share[c.edges].mean(axis=1)
        K = G.T@(pairs[:,None]*G)
        if pin=='fixed':
            K += m2*I
        elif pin=='weighted':
            K += m2*np.diag(share)
        elif pin=='matched':
            K += m2*np.diag(share/np.average(share,weights=c.area))
        kick = -h*K/2
        ll = 0. if keep=='rate' else observe(X,xo[j],C)
        step(P,X,kick,recoil)
        mean[P] += drive[j]
        if keep!='position':
            ll += observe(P,rate[j],I/(2*s))
        step(X,P,np.diag(h*share),s/2*I)
        if keep!='rate':
            ll += observe(X,xc[j],C)
        step(P,X,kick,recoil)
        cov[:] = (cov+cov.T)/2
        scores.append(ll)
    return np.array(scores)


def prepare(folder):
    info,tape,signs,receipts = common.receive(folder)
    if (tape['lab'].size or tape['rate'][:,:,3].any() or
            (0 in info['final_loads'] and 2 in info['final_loads'])):
        raise ValueError('wrong preparation')
    c = geometry.chart(info['faces'])
    flow = receive.loads(info,{k:v for k,v in tape.items() if k!='lab'})
    G,m2 = common.matrices(c)
    pos = observations(c,G,m2,tape)
    u = exposure(info,c)
    z = np.sqrt(1+np.arange(len(u)))[:,None]*u[:,:,0]
    d = expit(-z)
    mean = np.average(d,axis=1,weights=c.area)
    controls = dict(tide=d,common=np.broadcast_to(mean[:,None],d.shape),
                    opposite=d[:,c.opposite],unscaled=expit(-u[:,:,0]),
                    signed=expit(-np.sqrt(1+np.arange(len(u)))[:,None]*u[:,:,1]))
    faces = np.asarray(info['faces'])
    def phase(ex):
        return np.sqrt(ex[:,faces]).mean(axis=2)
    rates = tape['rate'][:,:,1]
    hand = {key:hands(signs,phase(value)) for key,value in controls.items()}
    hand['linear'] = hands(signs,np.sqrt(2)*d[:,faces].mean(axis=2))
    logp = [float(hands(signs,phase(expit(-k*z))).sum()) for k in GRID]
    trial = dict(key=folder.name,receipts=receipts,level=info['level'],
                 writes=len(d),strict=info['strict_repairs'],signs=int(np.count_nonzero(signs)),
                 hand_grid=logp,mean_share=mean.tolist(),spread=d.std(axis=1).tolist(),
                 opening_nonsingles=int(np.count_nonzero(np.asarray(info['initial_loads'])-1)),
                 per_write_signs=np.count_nonzero(signs,axis=1).tolist())
    return trial,(c,G,m2,pos,rates,flow@G),controls,hand,z


def audit(folder, calibration=None):
    row,inputs,controls,hand,z = prepare(folder)
    if calibration is not None:
        controls['from_hand'] = expit(-calibration*z)
    out = dict(hand=hand)
    for instrument in ['position','rate','joint']:
        results = {}
        for name,model in controls.items():
            results[name] = field(*inputs,model,keep=instrument)
        for pin in ('weighted','free'):
            results[pin] = field(*inputs,controls['tide'],pin=pin,keep=instrument)
        out[instrument] = results
    row['gains'] = {key:{k:(r['tide']-x).tolist() for k,x in r.items() if k!='tide'}
                    for key,r in out.items()}
    return row


def summarize(rows):
    half = lambda r: r['writes']//2
    result = {k:sum(t[k] for t in rows) for k in ('writes','strict','signs')}
    result['late_signs'] = sum(sum(r['per_write_signs'][half(r):]) for r in rows)
    result['late_writes'] = sum(r['writes']-half(r) for r in rows)
    for when in ['late','all']:
        result[when] = {}
        for k,tests in rows[0]['gains'].items():
            def score(name):
                return sum(sum(r['gains'][k][name][half(r) if when=='late' else 0:]) for r in rows)
            result[when][k] = {n:score(n) for n in tests}
    return result


def run(root):
    rows = []
    training = [prepare(root/f'L{l}-{s}')[0]['hand_grid'] for l,s in BOOKINGS if l==1]
    scores = np.sum(training,axis=0)
    calibration = float(GRID[np.argmax(scores)])
    print('hand calibration',calibration,flush=True)
    for l,s in BOOKINGS:
        row = audit(root/f'L{l}-{s}',calibration if l==2 else None)
        print(row['key'], row['writes'],flush=True)
        rows.append(row)
    return dict(trials=rows,hand_calibration=calibration,training=scores.tolist(),
                summary={str(l):summarize([t for t in rows if t['level']==l]) for l in [1,2]})


if __name__=='__main__':
    result = run(HERE/'records')
    HERE.joinpath('scores.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(result['summary']['2']['late'])
