"""Test a clock and a change of field normalization at the same measured source."""
import json
from types import SimpleNamespace
import numpy as np
from scipy.stats import norm,chi2

from . import local_rate as lr, polarity_clock as pc
from .local_rate import HERE,BOOKINGS,reader,cn,pr


def mapping(info):
    m = reader.layout(info)
    C = np.zeros((m.corners,m.n))
    C[np.asarray(info['faces']),np.arange(m.n)[:,None]] = 1.
    P = np.zeros((len(m.pair),m.corners))
    for f,e,_ in m.rings:
        P[e,f[:,None]] = .5
    if not np.all(P.sum(1)==1) or not np.all(C.sum(0)==3):
        raise ArithmeticError('open incidence')
    return C/C.sum(1)[:,None],P


def prepare(key):
    src,data = pr.record(key)
    # Recompute the source from the first openings and the gains.
    R = pc.region.Region(key)
    head,_ = pr.record(key,2)
    head.gain = head.gain.copy()
    head.gain[1] = 0.
    y = pr.predict(head,0.)[1][1]
    s = np.array([pc.contrast(R,h,y)[1] if R.admission(h) else 0.
                  for h in range(R.d.mesh.n)])
    old = json.loads((HERE/'polarity_clock.json').read_bytes())[key]
    check = np.zeros(len(s))
    for row in old:
        check[row['home']] = row['energy']
    np.testing.assert_allclose(s,check,rtol=0,atol=1.e-12)
    C,P = mapping(src.info)
    home = reader.layout(src.info).pair
    return src,data,(C@s,P,s[home].mean(1)),s


def weights(field,period=0.,factor=0.,direct=False):
    s,P,seam = field
    b = np.exp(-(period+factor)*s)
    d = np.exp(-(period-factor)*seam) if direct else P@np.exp(-(period-factor)*s)
    return b,d


def separate(m,U,E,gain,b,d):
    # Independent evaluator. Duplicate every seam for the two incident
    # rings and aggregate the two weighted forces after projection.
    addresses,loops,coeff = [],[],[]
    for f,ids,reverse in m.rings:
        start = sum(x.size for x in addresses)
        addresses.append(ids.ravel())
        loops.append((f,start+np.arange(ids.size).reshape(ids.shape),reverse))
        coeff.append(np.repeat(b[f],ids.shape[1]))
    ids = np.concatenate(addresses)
    rings,forces = cn.Mesh.evaluate(SimpleNamespace(rings=loops,size=m.size),U[ids])
    force = np.zeros_like(U)
    np.add.at(force,ids,forces*np.concatenate(coeff)[:,None,None])
    Q = E+gain[:,None,None]*cn.Y-force/3
    return U@cn.drift(Q*d[:,None,None]),Q,cn.channels(rings)


def forecast(src,b,d,other=False,digits=None):
    m = reader.layout(src.info)
    z = src.first
    if digits is not None:
        z = np.ldexp(np.rint(np.ldexp(z,digits)),-digits)
    if other:
        layout = cn.Mesh(src.info)
        a = np.expm1(1j*z)[:,None,None]
        U = np.eye(5)+a*pr.ports.P[m.port]+a.conj()*pr.ports.Q[m.port]
    else:
        U = reader.pulses(pr.ports.H[m.port],z)
    E = np.zeros_like(U)
    out = []
    for t,gain in enumerate(src.gain,1):
        old = cn.central(E)
        if t==3:
            U,E,loop = separate(layout,U,E,gain,b,d) if other else lr.rates(m,U,E,gain,b,d)
        else:
            if other:
                rings,F = layout.evaluate(U)
                loop = cn.channels(rings)
            else:
                loop,F = reader.loops_and_gradient(m,U)
            E = E+gain[:,None,None]*cn.Y-F/3
            U = U@(cn.drift(E) if other else reader.drift(E))
        out.append((old,cn.central(E),loop))
    return tuple(np.array(r) for r in zip(*out,strict=True))


def trials(theta):
    yield 'reference',0.,0.,False,None
    for sign in [1,-1]:
        for x in [1.,.1,.01,.001]:
            yield f'period {sign*x:g}',sign*x,0.,False,None
        for x in [sign,sign*.01]:
            yield f'kick {x:g}',x,x,False,None
            yield f'turn {x:g}',x,-x,False,None
            yield f'factor {x:g}',0.,x,False,None
            yield f'seam {x:g}',x,0.,True,None
        yield f'hand {sign}',sign/theta,0.,False,None
    for bits in [16,24]:
        yield f'round {bits}',0.,0.,False,bits


def stats(y,baseline,alternative):
    res = (y-baseline).ravel()
    change = (alternative-baseline).ravel()
    return np.array([len(res),res@res/3,change@change/3,res@change/3])


def parts(src,observed,ref,trial):
    m = reader.layout(src.info)
    out = {}
    for i,(y,r,t) in enumerate(zip(observed,ref,trial,strict=True)):
        start = 2 if i==1 else 3
        for name,window in [('all',slice(None)),('through24',slice(24)),('later',slice(24,None)),
                            ('first',slice(start,start+1))]:
            out[name] = out.get(name,0)+stats(y[window],r[window],t[window])
        detector = 'loops' if i==2 else 'electric'
        out[detector] = out.get(detector,0)+stats(y,r,t)
        for h,role in [(0,'home0'),(m.n-1,'last')]:
            e = src.info['faces'][h] if i==2 else np.flatnonzero((m.pair==h).any(1))
            out[role] = out.get(role,0)+stats(y[:,e],r[:,e],t[:,e])
    return out


def evaluate(v):
    n,err,dot2,observed = v
    if dot2<=1.e-20:
        return dict(n=int(n),error=err,upper=float(chi2.sf(err,n)))
    D = np.sqrt(dot2)
    return dict(distance=D,nats=dot2/2-observed,z=(dot2-observed)/D,
                baseline=observed/D,accuracy=float(norm.cdf(D/2)))


def run():
    theta = json.loads((HERE/'clock_fit.json').read_bytes())['calibration']['theta']
    archive = {f'L{l}-{s}':prepare(f'L{l}-{s}') for l,s in BOOKINGS}
    refs = {k:pr.predict(src,0.) for k,(src,*_) in archive.items()}
    result = {'sources':{},'scores':{}}
    for k,(_,_,(sf,P,se),s) in archive.items():
        result['sources'][k] = [[int(np.count_nonzero(v)),len(v),float(np.linalg.norm(v)),
                                 float(np.max(abs(v)))] for v in (s,sf,P@sf,se)]
    for name,g,f,direct,bits in trials(theta):
        scores,err = {},{}
        for k,(src,observed,field,s) in archive.items():
            b,d = weights(field,g,f,direct)
            pred = refs[k] if name=='reference' else forecast(src,b,d,digits=bits)
            alt = forecast(src,b,d,True,bits)
            err[k] = float(max(np.max(abs(x-y)) for x,y in zip(pred,alt,strict=True)))
            scores[k] = parts(src,observed,refs[k],pred)
        report = dict(check=err,individual={k:evaluate(v['all']) for k,v in scores.items()})
        for group in ['L1','L2','shorter']:
            keys = [k for k in scores if k.startswith(group) or
                    (group=='shorter' and k.startswith('L2') and k!='L2-6093')]
            report[group] = {q:evaluate(sum(scores[k][q] for k in keys)) for q in scores[keys[0]]}
        result['scores'][name] = report
        print(name,max(err.values()),report['L2']['all'],flush=True)
    return result


if __name__=='__main__':
    (HERE/'local_rate_trial.json').write_text(json.dumps(run(),indent=2,allow_nan=False)+'\n')
