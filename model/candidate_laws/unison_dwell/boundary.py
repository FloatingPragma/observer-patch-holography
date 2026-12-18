"""Two independent position reports, two signed equations, and the actual hand signs."""
import argparse
import json
from math import log
from pathlib import Path

import numpy as np
from scipy.stats import chi2

from ..unison import versions
from ..unison.round_screen import geometry, law, receive
from . import counter, read, repeat

H,S = law.H,law.S
RHO = 256.
GRID = np.arange(-40,81)/40
KICKS = ('neighbour','stiffness','kick_local','curvature','gap_squared')
DRIFTS = ('drift','drift_local')


def directions(c, G, m2, d):
    """K and its separately varied components. First four have nominal coefficient 1."""
    i,j = c.edges.T
    L = G.T @ G
    K0 = L+m2*np.eye(len(L))
    u = np.sqrt(c.area)
    bend = np.diag((L@(u*d))/(4*u))
    edge = (d[i]+d[j])/2
    K = G.T@(edge[:,None]*G)+np.diag(m2*d)+bend
    local = K - np.average(d,weights=c.area)*K0
    return (K-np.diag(np.diag(K)), K, local, bend, np.diag(d))


def unit(v):
    norm = np.linalg.norm(v)
    return v/norm if norm>1.e-12 else np.zeros_like(v)


def terms(w, residual, slope, var_const, lhs, rhs, cov):
    """Score and variance polynomials in displacement from the nominal coefficient."""
    return np.array([w@residual,w@slope,var_const+lhs@cov@lhs,2*lhs@cov@rhs,rhs@cov@rhs])


def hands(signs, d, faces, mean):
    # Compare the actual sign resets under the two phase exposures.
    base = np.zeros(signs.shape[1])
    extra = np.zeros_like(base)
    odd = np.arange(len(base))%2
    out = np.zeros(len(GRID))
    for t, obs in enumerate(signs):
        base += versions.THETA*mean[t]
        extra += versions.THETA*(d[t,faces].mean(axis=1)-mean[t])
        ask = obs!=0
        phase = base[ask,None]+extra[ask,None]*GRID
        angle = phase/2+odd[ask,None]*np.pi/4+(1-obs[ask,None])*np.pi/4
        prob = np.cos(angle)**2
        if np.any(prob<=0):
            raise ArithmeticError('zero probability, examine this setting')
        out += np.log(prob).sum(axis=0)
        base[ask] = extra[ask] = 0
    return out[80]-out


def observations(c, G, m2, tape):
    """Each position estimate uses one read only. No time smoothing or rate input."""
    basic = G.T@G+m2*np.eye(len(c.area))
    inverse = np.linalg.inv(basic)
    def position(y,pin):
        return (y@G+np.sqrt(m2)*pin)@inverse
    opened = position((tape['lo']+tape['hi'])/2,tape['rate'][:,:,0])
    closed = position(tape['close'],tape['rate'][:,:,2])
    return basic, inverse/S, opened, closed


def compare(c, G, m2, r, drive, d, opened, closed, basic, C):
    T,q = r.shape
    totals = {name:np.zeros(5) for name in KICKS+DRIFTS}
    Ks = [directions(c,G,m2,row) for row in d]
    mean = np.average(d,axis=1,weights=c.area)
    for t in range(T):
        # Chosen using prior reports and the exogenous load path.
        pred = drive[t].copy()
        if t:
            pred += r[t-1] - (H/2)*(Ks[t-1][1]+Ks[t][1])@closed[t-1]
        for name,b in zip(DRIFTS,(d[t],d[t]-mean[t])):
            w = unit(b*pred)
            residual = closed[t]-opened[t]-H*d[t]*r[t]
            var = 2*w@C@w+S/2*(w@w)
            totals[name] += terms(w,residual,-H*b*r[t],var,H*d[t]*w,H*b*w,np.eye(q)/(2*S))

        # A disjoint pair. Its closing report never uses r[t]'s imprecision.
        if t%2 or t+1>=T:
            continue
        M = (H/2)*(Ks[t][1]+Ks[t+1][1])
        residual = r[t+1]-r[t]-drive[t+1]+M@opened[t+1]
        for j,name in enumerate(KICKS):
            w = unit(Ks[t][j]@closed[t])
            B = (H/2)*(Ks[t][j]+Ks[t+1][j])
            var = w@w/S+(S/2)*(w@basic@w)
            totals[name] += terms(w,residual,B@opened[t+1],var,M@w,B@w,C)
    return {k:v.tolist() for k,v in totals.items()}


def trial(folder):
    logbook,tape,signs,receipts = read.receive(folder)
    if ((0 in logbook['final_loads'] and 2 in logbook['final_loads']) or
            tape['rate'][:,:,3].any() or len(signs)!=logbook['passes']):
        raise ValueError('incomplete or launched')
    r = tape['rate'][:,:,1]
    T,q = r.shape
    result = dict(key=folder.name, receipts=receipts, writes=T, pairs=T//2,
                  signs=int((signs!=0).sum()), checks=max(0,T-1)*q)
    if not T:
        return dict(**result, pivot=0., scores={k:[0.]*5 for k in KICKS+DRIFTS},
                    hand_log_ratio=np.zeros_like(GRID).tolist())
    faces = np.array(logbook['faces'])
    c = geometry.chart(faces)
    G,m2 = read.matrices(c)
    d = counter.replay(c,r)
    if tape['lab'][0].any() or not np.array_equal((r[:-1]**2>=6)[:,faces],tape['lab'][1:]):
        raise ValueError('bad decision')
    flow = receive.loads(logbook, {k:v for k,v in tape.items() if k!='lab'})
    drive = flow@G
    K0,C,opened,closed = observations(c,G,m2,tape)
    diff = opened[1:]-closed[:-1]
    pivot = (S/2)*float(np.sum((diff@K0)*diff))
    scores = compare(c,G,m2,r,drive,d,opened,closed,K0,C)
    hand = hands(signs,d,faces,np.average(d,axis=1,weights=c.area))
    return dict(**result,pivot=pivot,scores=scores,hand_log_ratio=hand.tolist())


def log_mixture(coefficients, delta):
    a,b,c,d,e = coefficients
    score = a+b*delta
    var = c+delta*(d+delta*e)
    if np.min(var)<-1.e-8:
        raise ArithmeticError('negative variance')
    return (score**2/(RHO+var)-np.log1p(var/RHO))/2


def retained(grid,values,threshold):
    indices = np.flatnonzero(values<log(threshold))
    groups = np.split(indices,np.flatnonzero(np.diff(indices)>1)+1)
    return [[float(grid[u[0]]),float(grid[u[-1]])] for u in groups if len(u)]


def summarize(rows):
    result = {k:sum(r[k] for r in rows) for k in ('writes','pairs','signs','checks','pivot')}
    if result['checks']:
        result['pivot_tail'] = float(2*min(chi2.cdf(result['pivot'],result['checks']),
                                           chi2.sf(result['pivot'],result['checks'])))
    contrasts = {}
    for name in KICKS+DRIFTS+('hand_local',):
        grid = GRID[40:81] if name=='gap_squared' else GRID
        nominal = 0 if name=='gap_squared' else 1
        if name=='hand_local':
            values = np.sum([r['hand_log_ratio'] for r in rows],axis=0)
        else:
            a = np.sum([r['scores'][name] for r in rows],axis=0)
            values = log_mixture(a,grid-nominal)
        contrasts[name] = dict(at_zero=float(values[grid==0][0]), at_one=float(values[grid==1][0]),
                               retained_20=retained(grid,values,20),retained_160=retained(grid,values,160))
    return dict(**result,contrasts=contrasts)


def report(root,bookings):
    rows = [trial(root/f'L{l}-{seed}') for l,seed in bookings]
    return dict(trials=rows,summary=summarize(rows),by_level={
        'L'+str(l):summarize([r for r in rows if r['key'].startswith(f'L{l}-')]) for l in (1,2)})


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('root',type=Path,nargs='?',default=repeat.HERE)
    opts = parser.parse_args()
    result = dict(development=report(opts.root/'records',counter.FRESH),
                  new=report(opts.root/'repeat',repeat.BOOKINGS))
    print(json.dumps(result,indent=2,allow_nan=False))
