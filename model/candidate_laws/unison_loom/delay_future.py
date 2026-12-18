"""Predict the signs of later, withheld detector contrasts from prefix delays only."""
import json
import numpy as np
from scipy.optimize import isotonic_regression
from scipy.sparse.csgraph import shortest_path

from .delay_chart import HERE, WINDOW, table, design
from .delay_rank import recover, frame

CUT = 24
NAMES = ('common','slow','other','surface','angle')


def read_prefix(rows,name):
    """Recompute the stops with the fixed threshold. Never inspect a later column."""
    from .delay_readings import detect, events
    return np.array([[detect(events(np.array(d['reading'][:CUT])),np.log(40*WINDOW))
                      for d in q[name]] for q in rows],int)


def map_times(times,ids,held,u,v,kind):
    if times.shape[1]!=len(ids) or held in ids:
        raise ValueError('included target detector')
    if kind=='common':
        return times.mean(axis=1)
    if kind in ('slow','other'):
        # With one omission the full hat matrix has leverage 1/3.
        # Keep its two integer sums separate so a half-write stays exact.
        if len(ids)==len(u)-1 and len(np.unique(ids))==len(ids):
            rational = times @ (1+3*u[held,ids])
            radical = times @ v[held,ids]
            return (rational+(3 if kind=='slow' else -3)*radical/np.sqrt(5))/8
        a = design(frame(u,v if kind=='slow' else -v))
        return (times@np.linalg.pinv(a[ids]).T)@a[held]
    if kind=='surface':
        d = shortest_path(v==1,unweighted=True)
    elif kind=='angle':
        d = np.arccos(np.clip(u+v/np.sqrt(5),-1,1))
    else:
        raise ValueError('unrecognized model')
    # Each possible origin is a hypothesis. Profile the emission time and slope.
    x = d[:,ids]-d[:,ids].mean(axis=1,keepdims=True)
    y = times-times.mean(axis=1,keepdims=True)
    slopes = np.maximum(y@x.T/np.sum(x*x,axis=1),0.)
    residual = np.sum((y[:,None,:]-slopes[:,:,None]*x)**2,axis=2)
    tied = residual<=residual.min(axis=1,keepdims=True)+1.e-9
    change = slopes*(d[:,held]-d[:,ids].mean(axis=1))
    return times.mean(axis=1)+(tied*change).sum(axis=1)/tied.sum(axis=1)


def predict_delays(readings,u,v,kind):
    votes = np.zeros_like(readings)
    timing = np.zeros_like(readings,dtype=float)
    for held in range(12):
        ids = np.delete(np.arange(12),held)
        z = readings[:,ids]
        votes[:,held] = np.sign(np.sign(z).sum(axis=1))
        timing[:,held] = map_times(np.where(z==0,CUT+1,abs(z)),ids,held,u,v,kind)
    return votes,timing


def lag(times):
    return np.floor(.5+np.arange(CUT+1,WINDOW+1)-times[:,:,None]).astype(int)


def calibrate(timing,votes,observed):
    """Fit one nondecreasing probability, with one virtual hit and miss per lag."""
    ok = votes!=0
    x = lag(timing)[ok].ravel()
    y = ((observed[ok]>0)==(votes[ok,None]>0)).ravel()
    levels,index = np.unique(x,return_inverse=True)
    index = index.ravel()
    hits = np.bincount(index,weights=y.astype(float))
    n = np.bincount(index)
    fit = isotonic_regression((hits+1)/(n+2),weights=n+2)
    return dict(delta=levels.tolist(),prob=np.maximum(.5,fit.x).tolist(),
                hits=hits.astype(int).tolist(),count=n.tolist())


def forecast(prefix,u,v,calibration):
    out = {}
    for name,curve in calibration.items():
        votes,times = predict_delays(prefix,u,v,name)
        weight = np.interp(lag(times),curve['delta'],curve['prob'])
        out[name] = .5+votes[:,:,None]*(weight-.5)
    return out


def comparison(y,p,q):
    """Paired Brier gain and independent detector-noise range bound.

    Pool every use of a particular detector at one label of a settlement.
    No assumption of independence between queries using the same readings.
    """
    diff = (y-q)**2-(y-p)**2
    spans = (2*np.abs(p-q)).reshape(-1,12,12,WINDOW-CUT).sum(axis=1)
    eps = np.sqrt(.5*np.log(20)*np.sum(spans**2))/y.size
    return dict(gain=float(diff.mean()),lower=float(diff.mean()-eps),
                per_sphere=diff.reshape(-1,12,12,WINDOW-CUT).mean(axis=(1,2,3)).tolist())


def spatial(y,p):
    """An arbitrary mean per question and label, common to all twelve directions."""
    w = p-p.mean(axis=1,keepdims=True)
    norm = np.linalg.norm(np.abs(w).reshape(-1,12,12,WINDOW-CUT).sum(axis=1))
    z = np.sum(w*y)/norm
    b = 2*np.sum(w*(y>0))/norm
    return dict(normalized=float(z),upper=float(np.exp(-.5*max(0.,z)**2)),
                signs=float(b),sign_upper=float(np.exp(-.5*max(0.,b)**2)))


def experiment(db,name):
    rows = [q for k,data in db.items() if k.startswith('L2-') for q in data['questions']]
    def later(part):
        return np.array([[d['reading'][CUT:] for d in q[name]] for q in part])
    # Use the independent training loop histories to recover the graph for both meters.
    calibration = [q for q in rows[:24]]
    train = np.array([[abs(d['observed']) or WINDOW+1 for d in q['loops']] for q in calibration])
    u,v,_ = recover(train)
    early = read_prefix(calibration,name)
    late = later(calibration)
    curves = {}
    for kind in NAMES:
        votes,times = predict_delays(early,u,v,kind)
        curves[kind] = calibrate(times,votes,late)
    test = read_prefix(rows[24:],name)
    scores = forecast(test,u,v,curves)
    # Open the measured signs only after every probability is fixed.
    raw = later(rows[24:])
    y = (raw>0).astype(float)
    truth = np.array([2*q['truth']-1 for q in rows[24:]])
    votes,_ = predict_delays(test,u,v,'slow')
    err = np.array([[d['half_gap'][CUT:] for d in q[name]] for q in rows[24:]])
    noise = raw-truth[:,None,None]*err
    if np.min(abs(raw))<1.e-7 or np.min(abs(noise))<1.e-7:
        raise ArithmeticError('ambiguous sign')
    base = np.full_like(y,.5)
    return dict(count=y.size,undecided=int(np.sum(votes==0)),incorrect=int(np.sum(votes*truth[:,None]<0)),
                calibration=curves,brier={k:float(((p-y)**2).mean()) for k,p in scores.items()},
                noise={k:float(((p-(noise>0))**2).mean()) for k,p in scores.items()},
                direction={k:spatial(raw,p) for k,p in scores.items()},
                comparisons={k:comparison(y,scores['slow'],q) for k,q in dict(coin=base,**scores).items()})


def run():
    data = json.loads((HERE/'delay_readings.json').read_bytes())
    return {name:experiment(data,name) for name in ['loops','electric']}


if __name__=='__main__':
    results = run()
    (HERE/'delay_future.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
    for name,r in results.items():
        print(name,r['count'],r['undecided'],r['incorrect'])
        print(r['brier'],r['noise'])
        for k,v in r['comparisons'].items():
            print(k,np.round([v['gain'],v['lower'],*v['per_sphere']],6))
