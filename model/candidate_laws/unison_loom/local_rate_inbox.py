"""Predict the first copy of an opening, before it enters a receiver's history."""
from types import SimpleNamespace
import json
import numpy as np
from scipy.stats import chi2

from ..chime import memory
from . import cutoff_paths, inside_out, phase_copies, balance, local_rate_trial as trial
from .local_rate import HERE,BOOKINGS,reader,pr
from .polarity_clock import contrast,region

TRIALS = [1.,-1.,.01,-.01,.001,-.001]


def panel(info,D):
    m = reader.layout(info)
    seam = D[:,m.pair].min(2)
    delay = seam.max(1)
    frontier = seam==delay[:,None]
    # Assign one receiver per seam among those with the shortest
    # complete-input delay. Prefer the smallest address in a tie.
    assignment = np.where(frontier,seam,999).argmin(0)
    if not np.all(delay[assignment]==20) or not np.all(frontier[assignment,np.arange(len(m.pair))]):
        raise ArithmeticError('incomplete cover')
    owners = phase_copies.holders(m)[0]
    loops = np.stack([D[:,row].min(1) for row in owners],axis=1)
    return delay,frontier,assignment,int(np.sum(loops>=delay[:,None]))


def extract(info,raw,distance,v,m,slots):
    """Read no origin later than v minus its actual header delay."""
    dt = distance[m.pair]
    length = int(v-dt.min(1).max())
    if length<4 or v<distance.max()+3:
        raise ValueError('first three writes or input prefix incomplete')
    side = dt.argmin(1)
    ids = np.arange(len(side))
    home,pos = m.pair[ids,side],m.slot[ids,side]
    if np.any(distance[home]+length>v):
        raise ValueError('unavailable contact')
    code = raw[:length,home,pos].astype(int)
    gains = ((code//3%3-code//27)*(1-2*side)).astype(float)
    # Both openings at either endpoint. Payload seams use face order.
    col = np.argmax(slots[home]==ids[:,None],axis=1)
    if not np.all(slots[home,col]==ids):
        raise ValueError('unknown edge')
    pair = np.ascontiguousarray(raw[:2,:,3:3+6*8]).view('<f8')
    diff = pair[:,home,col]-pair[:,home,col+3]
    src = pr.Source(info,np.sqrt(1/3)*diff[0]/2,gains)
    return src,diff[1]>0,raw[:3,:,:3].astype(int)


def load_source(m,src,offers,codes):
    C = balance.loops(src.info,balance.design(src.info)[0])
    d = SimpleNamespace(mesh=m,stock=codes[:,:,0]//27,gains=src.gain[:2],
                        offers=np.stack([src.first>0,offers]),C=C)
    R = region.Region.from_tuples(d,src.info,codes[1])
    gain = src.gain[:2].copy()
    gain[1] = 0.
    y = pr.predict(pr.Source(src.info,src.first,gain),0.)[1][1]
    s = np.array([contrast(R,h,y)[1] if R.admission(h) else 0. for h in range(m.n)])
    A,P = trial.mapping(src.info)
    return A@s,P,s[m.pair].mean(1)


def forecast(src,field):
    # Entry k uses gains only up to and including k. Later inputs are
    # batched for speed. Opening k+1 is the preceding closing mean.
    def response(s=src,x=0.,bits=None):
        return trial.forecast(s,*trial.weights(field,x),digits=bits)[1]
    no = pr.Source(src.info,src.first,np.zeros_like(src.gain))
    return {'ordinary':response(),'no_transfer':response(no),
            **{f'{x:g}':response(src,x) for x in TRIALS},
            **{f'bits{k}':response(src,bits=k) for k in [16,24]}}


def delivered(raw,m,slots):
    """Read either of the two authenticated copies. Check both."""
    result = []
    for side in [0,1]:
        h = m.pair[:,side]
        pos = np.argmax(slots[h]==np.arange(len(h))[:,None],axis=1)
        words = np.ascontiguousarray(raw[:,:,3:-2]).view('<f8')
        result.append(np.array([(words[:,h,pos]+words[:,h,pos+3])/2,words[:,h,pos+18]]))
    np.testing.assert_array_equal(*result)
    return result[0]


def summarize(y,F):
    base = F['ordinary']
    r = y-base
    total = np.sum(r*r)/3
    out = {'n':y.size,'rmse':np.sqrt(3*total/y.size),'upper':float(chi2.sf(total,y.size))}
    for k,g in F.items():
        if k=='ordinary':
            continue
        d = g-base
        D = np.sqrt(np.sum(d*d)/3)
        gain = np.sum((g-y)**2)/6-total/2
        out[k] = dict(rmse=float(np.sqrt(np.mean((g-y)**2))),nats=gain,distance=D,
                      z=float(D-np.sum(r*d)/(3*D)) if D>0 else None)
    return out


def inputs(key):
    _,D,(parents,raw,_) = cutoff_paths.archive(key)
    if not np.array_equal(D,inside_out.counts(parents,len(raw))):
        raise ValueError('missing receipt')
    info = pr.record(key,1)[0].info
    public = {k:info[k] for k in ['level','partners','faces']}
    return public,raw,D


def evaluate(key):
    info,raw,D = inputs(key)
    m = reader.layout(info)
    slots = memory.chart(info)[2]
    delay,frontier,choice,loops = panel(info,D)
    n = min(59,len(raw)-21)
    first = int(choice[0])
    src,offers,codes = extract(info,raw,D[first],n+20,m,slots)
    field = load_source(m,src,offers,codes)
    # At each listener's last eligible issue check the complete prefix.
    # Earlier issues use the identical shorter tuple lists by construction.
    for h,gap in enumerate(delay):
        length = min(59,len(raw)-1-gap)
        prev,o,c = extract(info,raw,D[h],length+gap,m,slots)
        np.testing.assert_array_equal(prev.first,src.first)
        np.testing.assert_array_equal(prev.gain,src.gain[:length])
        np.testing.assert_array_equal(o,offers)
        np.testing.assert_array_equal(c,codes)
    predictions = forecast(src,field)
    # Stop an independent full forecast at an earlier issue, with
    # everything outside the actual receiver history erased.
    stop = min(n-1,17)
    cut = stop+20
    hidden = raw.copy()
    hidden[np.arange(1,len(raw)+1)[:,None]+D[first]>cut] = 255
    u,a,b = extract(info,hidden,D[first],cut,m,slots)
    alt = forecast(u,load_source(m,u,a,b))
    mismatch = max(float(np.max(abs(v-predictions[k][:stop]))) for k,v in alt.items())
    if mismatch>1.e-8:
        raise ArithmeticError('later input used')
    # Outcomes are not available to the forecast above.
    o,c = delivered(raw,m,slots)
    predictions['copy'] = c[:n]
    def take(h=None):
        gap = 20 if h is None else int(delay[h])
        ids = np.arange(len(slots)*3//2) if h is None else np.flatnonzero(frontier[h])
        end = min(n,len(raw)-gap-1)
        return o[4:end+1,ids].ravel(),{k:v[3:end,ids].ravel() for k,v in predictions.items()}
    Y,forecasts = take()
    local = {}
    for h in range(m.n):
        v = summarize(*take(h))
        local[str(h)] = [v['n'],v['rmse'],v['copy']['rmse'],v['1']['nats'],v['0.01']['nats']]
    detail = dict(last_label=n+1,latest_issue=n+20,homes=len(set(choice)),
                  loops=loops,assigned=choice.tolist(),errors=mismatch,
                  scores=summarize(Y,forecasts),listeners=local,
                  receiver={str(h):summarize(*take(h)) for h in [0,m.n-1]})
    return detail,Y,forecasts


def run():
    out,ys,pred = {},[],{}
    for l,s in BOOKINGS:
        if l!=2:
            continue
        key = f'L{l}-{s}'
        doc,y,methods = evaluate(key)
        out[key] = doc
        ys.append(y)
        for k,v in methods.items():
            pred.setdefault(k,[]).append(v)
        print(key,doc['scores']['n'],doc['scores']['rmse'],flush=True)
    out['L2'] = summarize(np.concatenate(ys),{k:np.concatenate(v) for k,v in pred.items()})
    print(out['L2'],flush=True)
    return out


if __name__=='__main__':
    (HERE/'local_rate_inbox.json').write_text(json.dumps(run(),separators=(',',':')).replace('],','],\n')+'\n')
