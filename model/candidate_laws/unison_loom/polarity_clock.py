"""Test one source-dependent phase at the next local increment of the same home."""
import json
import numpy as np

from . import clock_fit as clock, polarity_region as region, product_replay
from .law import HERE,BOOKINGS
from .latency import packet


def contrast(R,h,y,*,same_loops=True):
    _,e,law = R.count(h)
    C = R.d.C[e][:,R.faces[h]].astype(int)
    j = R.d.gains[R.index,e]
    v = np.array(list(law))
    take = (v@C==j@C).all(1) if same_loops else np.ones(len(v),bool)
    v = v[take]
    w = np.array(list(law.values()),float)[take]
    w /= w.sum()
    # By default compare only with the same circulation.
    weights = np.zeros(len(y))
    weights[e] = (j-w@v)/6
    pure = (j@j-w@np.sum(v*v,axis=1))/12
    source = pure+weights@y
    direct = (np.sum((y[e]+j)**2)-w@np.sum((y[e]+v)**2,axis=1))/12
    if abs(direct-source)>1.e-12:
        raise ArithmeticError('incorrect cross term')
    return len(w),float(source),float(pure),weights


def extract(key,book):
    R = region.Region(key)
    src,_ = product_replay.record(key,2)
    src.gain = src.gain.copy()
    src.gain[1] = 0.
    y = product_replay.predict(src,0.)[1][1]
    _,_,_,j,o,c,_,_ = packet(key)
    measured = (c[1]+o[2])/2-j[1]
    signs = clock.observations(key,book,stop=book[key]['writes'])
    span = signs[(signs['write']>=3)&(signs['write']-signs['age']<3)]
    if len(np.unique(span['origin']))!=len(span):
        raise ValueError('two outcomes for one increment')
    W = np.zeros((2,len(y)))
    totals = np.zeros(2)
    rows,exposures = [],[]
    for h in range(R.d.mesh.n):
        if not R.admission(h):
            continue
        count,s,pure,v = contrast(R,h,y)
        if count==1:
            continue
        estimate = pure+v@measured
        for i,z in enumerate([s,s-pure]):
            W[i] += z*v
            totals[i] += z*z
        obs = span[span['origin']==h]
        item = dict(home=h,alternatives=count,energy=s,pure=pure,measured=float(estimate),
                    se=float(np.sqrt(1.5)*np.linalg.norm(v)),read=None)
        if len(obs):
            a = obs[0]
            item['read'] = dict(write=int(a['write']),end=int(a['end']),age=int(a['age']),
                                stay=bool(a['stay']),plus=bool(a['plus']))
            exposures.append((a,s))
        rows.append(item)
    # Regression estimates of full energy and of its cross term alone.
    check = np.column_stack((totals,totals+W@(measured-y),1.5*np.sum(W*W,axis=1)))
    return rows,exposures,check


def decision(p,q,step=2.e-5):
    # Under p sum log(q/p) over the independent signs. Round each
    # contribution downward. The total rounding width is at most n*step.
    a = np.floor(np.log(q/p)/step).astype(int)
    b = np.floor(np.log((1-q)/(1-p))/step).astype(int)
    pdf = np.ones(1)
    start = 0
    for x,y,t in zip(a,b,p,strict=True):
        lo = min(x,y)
        start += lo
        grow = np.zeros(len(pdf)+abs(x-y))
        grow[x-lo:x-lo+len(pdf)] += t*pdf
        grow[y-lo:y-lo+len(pdf)] += (1-t)*pdf
        pdf = grow
    if abs(pdf.sum()-1)>1.e-10:
        raise ArithmeticError("lost sign mass")
    grid = (np.arange(len(pdf))+start)*step
    def accuracy(offset):
        return float(1-.5*(pdf@np.exp(np.minimum(grid+offset,0.))))
    return [accuracy(len(p)*step),accuracy(0.)]


def test_shift(d,theta,shift):
    phase = d['age']*theta
    p = clock.plus(d,phase)
    q = clock.plus(d,phase-shift)
    if not np.all((0<p)&(p<1)&(0<q)&(q<1)):
        raise ValueError('non-interior detector')
    a = np.log(q/p)
    b = np.log((1-q)/(1-p))
    ll = np.where(d['plus'],a,b)
    H = np.sqrt(p*q)+np.sqrt((1-p)*(1-q))
    if np.any(H+1.e-12<abs(np.cos(shift/2))):
        raise ValueError('affinity below hand overlap')
    # TV <= sqrt(1-affinity^2), and TV >= 1-affinity.
    def upper(v):
        return float((1+np.sqrt(max(0.,1-v*v)))/2)
    return dict(nats=float(ll.sum()),expected=float((p*a+(1-p)*b).sum()),
                sd=float(np.linalg.norm(np.sqrt(p*(1-p))*(a-b))),
                lower=float(1-np.prod(H)/2),upper=upper(np.prod(H)),
                unrestricted=upper(np.prod(np.cos(shift/2))),
                rms=float(np.sqrt(np.mean(shift**2))),max=float(np.max(abs(shift))))


def score(samples,theta,limited=False):
    d = np.array([a for a,_ in samples],dtype=samples[0][0].dtype)
    s = np.array([v for _,v in samples])
    shifts = dict(delay=s,advance=-s,common=np.full(len(s),np.sqrt(np.mean(s*s))),
                  stop=np.full(len(s),theta),small=s/10)
    out = dict(n=len(d),plus=int(d['plus'].sum()),stationary=int(d['stay'].sum()),
                cases={k:test_shift(d,theta,v) for k,v in shifts.items()})
    if limited:
        phase = d['age']*theta
        for name in ['delay','advance','small']:
            out['cases'][name]['accuracy'] = decision(clock.plus(d,phase),
                                                     clock.plus(d,phase-shifts[name]))
    return out


def run():
    book = json.loads((HERE/'manifest.json').read_bytes())
    theta = json.loads((HERE/'clock_fit.json').read_bytes())['calibration']['theta']
    out = dict(phase=theta)
    for level in [1,2]:
        samples = []
        checks = []
        for l,s in BOOKINGS:
            if l!=level:
                continue
            key = f'L{l}-{s}'
            rows,exp,check = extract(key,book)
            out[key] = rows
            samples.extend(exp)
            checks.append(check)
        result = {}
        for name,(x,y,v) in zip(['energy','cross'],sum(checks),strict=True):
            result[name] = dict(gain=float(y/x),se=float(np.sqrt(v)/x),power=float(x))
        if level==2:
            result['all'] = score(samples,theta)
            for cap in [24,60]:
                short = [row for row in samples if row[0]['write']<=cap]
                late = np.array([s for a,s in samples if a['write']>cap])
                prefix = score(short,theta,True)
                for name,factor in [('delay',1),('advance',1),('small',.1)]:
                    tail = np.sqrt(1-np.prod(np.cos(factor*late/2)**2))/2
                    case = prefix['cases'][name]
                    case['all_upper'] = float(min(1.,case['accuracy'][1]+tail))
                result['through'+str(cap)] = prefix
            local = [row for row in samples if row[0]['stay']]
            result['stay'] = score(local,theta) if local else None
        out[f'L{level}'] = result
        print(level,result,flush=True)
    return out


if __name__=='__main__':
    (HERE/'polarity_clock.json').write_text(json.dumps(run(),indent=2,allow_nan=False)+'\n')
