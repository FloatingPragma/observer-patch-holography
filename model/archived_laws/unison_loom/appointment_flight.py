"""Do fixed launch speeds preserve the clock readings in the expanding timing control?"""
import json
import numpy as np

from . import appointment_chart as chart, travel
from .appointment_clock import HERE, KEYS, NOMINAL, PAD, TAU

H = .001


def paths(key):
    spec = json.loads((HERE/'appointment_chart.json').read_bytes())
    lam = spec['period']
    offsets = np.array(spec['records'][key]['offsets'])
    raw,_,legs,_,steps,d = travel.prep(key)
    mesh = raw.mesh
    edge = np.full((mesh.n,mesh.n),-1,int)
    i,j = mesh.pair.T
    edge[i,j] = edge[j,i] = np.arange(len(i))
    start,_ = chart.itinerary(mesh,offsets,spec['winding'],4)
    times = []
    for r,ids in enumerate(legs[:len(d)]):
        t = []
        for x,y in zip(ids,ids[1:]):
            a,b = x%mesh.n,y%mesh.n
            if a!=b:
                e = edge[a,b]
                w = x//(mesh.n*4)
                if e<0 or w!=d['write'][r]-1:
                    raise ValueError('unmatched journey')
                t.append(float(w+start[e]+2*lam))
        if len(t)!=steps[r] or np.any(np.diff(t)<2*lam-1.e-12):
            raise ValueError('wrong hand path')
        times.append(t)
    return d,times,lam


def arguments(times,h=H):
    row = np.repeat(np.arange(len(times)),list(map(len,times)))
    t = np.exp(h*np.array([x for path in times for x in path]))
    return row,t


def phase(d,args,lam,c,h=H):
    row,t = args
    loss = -np.log1p(-h*lam*c*t)/(h*lam) if h else t*c
    # Modulo full turns the start/end offsets disappear.
    total = np.bincount(row,loss,minlength=len(d))
    slope = np.bincount(row,t/(1-h*lam*c*t),minlength=len(d))
    return NOMINAL*d['age']-TAU*total,-TAU*slope


def ratio(d,args,lam,c,half):
    """Lower log gain over every speed normalization within half of c."""
    angle,slope = phase(d,args,lam,c)
    q = travel.cf.plus(d,NOMINAL*d['age'])
    z = d['cross']*np.exp(-1j*angle)
    side = np.where(d['plus'],1,-1)
    r = side*(d['offset']+z.real)+1-d['plus'].astype(int)
    k = TAU*np.bincount(args[0],minlength=len(d))
    # On the L2 interval t < 60, c <= 1.30, lambda < .013.
    # The phase derivatives are bounded by 1.08 k and 0.0001 k.
    upper = r+abs(z)*((1.08*k)**2+.0001*k)*(half**2/2)+PAD
    if upper.min()<=0.:
        raise ValueError('check sign probability')
    log = np.log(np.where(d['plus'],q,1-q)/upper).sum()
    return float(log-abs((side*z.imag*slope/upper).sum())*half)


def profile(d,args,lam):
    if args[1].max()>np.exp(.06) or lam>=.013:
        raise ValueError('recheck derivative bounds')
    half = (1.30-.25)/2
    centre = np.array([.25+half])
    best = np.inf
    sampled = np.inf
    point = None
    for _ in range(18):
        keep = []
        for c in centre:
            lower = ratio(d,args,lam,c,half)
            if lower>sampled:
                best = min(best,lower)
                continue
            actual = ratio(d,args,lam,c,0.)
            if actual<sampled:
                sampled,point = actual,c
            keep.append((c,lower))
        if not keep:
            raise ValueError('lost intervals')
        half /= 2
        centre = [c+v for c,_ in keep for v in (-half,half)]
    best = min(best,min(b for _,b in keep))
    return dict(lower=best,sample=float(point),sample_gain=sampled)


def outcome(d,paths,lam):
    args = arguments(paths)
    q = travel.cf.plus(d,NOMINAL*d['age'])
    p = travel.cf.plus(d,phase(d,args,lam,1.)[0])
    y = d['plus']
    fixed = np.log(np.where(y,q/p,(1-q)/(1-p)))
    expected = q@np.log(q/p)+(1-q)@np.log((1-q)/(1-p))
    out = dict(count=len(d),crossings=len(args[0]),travelling=sum(bool(r) for r in paths),
               fixed=float(fixed.sum()),expected=float(expected),
               refitted=profile(d,args,lam))
    return out


def collect():
    cases = {}
    joint,all_paths = [],[]
    for k in KEYS:
        d,rows,lam = paths(k)
        cases[k] = outcome(d,rows,lam)
        joint.append(d)
        all_paths.extend(rows)
    pooled = outcome(np.concatenate(joint),all_paths,lam)
    return dict(cases=cases,pooled=pooled)


if __name__=='__main__':
    print(json.dumps(collect(),indent=2,allow_nan=False))
