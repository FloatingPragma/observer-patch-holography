"""Finite modular hand and optical clock comparison, on delivered Loom signs."""
import json

import numpy as np

from . import clock_fit as cf
from .law import HERE, BOOKINGS

GAP = np.log(3.)
TAU = 2*np.pi
ALPHA = .05


def unitary(u, odds=3.):
    """Schrödinger implementation σ^(iu) on the full noncommutative hand."""
    sigma = np.array([odds]*3+[1.]*2)/(3*odds+2)
    return np.diag(np.exp(1j*u*np.log(sigma)))


def observed(d, phase):
    p = cf.plus(d,phase)
    return np.where(d['plus'],p,1-p)


def limits(u,v,T):
    """Both orientations. The half-line limits are the individual summands."""
    if np.any((u<=1)|(v<=u)|(v>=T)):
        raise ValueError('need interior active endpoints')
    return (np.log1p((v-u)/(u-1)), np.log1p((v-u)/(T-v)))


def envelope(d, radius):
    """Maximize each observed sign probability over [-radius,+radius]."""
    base = np.where(d['plus'],d['offset'],1-d['offset'])
    b = np.where(d['plus'],d['cross'],-d['cross'])
    angle = np.maximum(0.,abs(np.angle(b))-radius)
    return base+abs(b)*np.cos(angle)


def interior(d,T):
    return (d['write']-d['age']>1)&(d['write']<T)


def compare(d,T,frozen):
    use = interior(d,T)
    rows = d[use]
    t = T[use]
    v = rows['write']
    u = v-rows['age']
    left,right = limits(u,v,t)
    ref = cf.score(rows,frozen)
    def gain(width):
        return float(ref-np.log(envelope(rows,GAP/TAU*width)).sum())
    both = left+right
    lo,hi = 0.,1.
    # The cutoff is pointwise for a composite null, with a floating point guard.
    cut = -np.log(ALPHA)+1.e-7
    while gain(hi*both)>cut:
        hi *= 2
    for _ in range(42):
        mid = (lo+hi)/2
        if gain(mid*both)>cut:
            lo = mid
        else:
            hi = mid
    # Exact relabelling control in log coordinates, avoiding underflow.
    log_ratio = -TAU*frozen/GAP
    phase = (u*log_ratio-v*log_ratio)*GAP/TAU
    p = observed(rows,phase)
    return dict(eligible=len(d),interior=len(rows),origins=len(np.unique(rows['origin'])),
                log_frozen=ref,gain_zero=gain(0.),gain_future=gain(left),
                gain_past=gain(right),gain_interval=gain(both),
                scale_lower_95=lo,exponential_gain=float(ref-np.log(p).sum()))


def journey(d,T,frozen):
    """Every sign of a hand starting at 0, including endpoint exclusions."""
    out = []
    for x in d[d['origin']==0]:
        v,age = int(x['write']),int(x['age'])
        u = v-age
        width = sum(limits(u,v,T))/TAU if u>1 and v<T else None
        out.append(dict(start=u,end=v,read_at=int(x['end']),stayed=bool(x['stay']),
                        plus=bool(x['plus']),predicted_modular_gap=age*frozen/GAP,
                        elapsed_over_R_if_identified=TAU*age*frozen/GAP,
                        remaining_delay_ratio_if_identified=np.exp(-TAU*age*frozen/GAP),
                        max_affine_current_gap=width,probability=float(observed(x,age*frozen)),
                        best_affine_probability=(None if width is None else
                                                 float(envelope(x,width*GAP)))))
    return out


def quartets(d,T):
    """First four consecutive interior trigger writes per origin, if present."""
    groups = []
    for i in np.unique(d['origin']):
        site = d[d['origin']==i]
        v = site['write']
        if np.any(np.diff(v) <= 0):
            raise ValueError('non-unique origin at one write')
        match = np.flatnonzero((v[3:]-v[:-3]==3)&(v[:-3]>1)&(v[3:]<T))
        if len(match):
            group = site[match[0]:match[0]+4]
            if np.any(group['age'][1:]!=1):
                raise ValueError('missing local reset')
            groups.append(group)
    return groups


def audit_panel(d,name,book,frozen):
    T = book[name]['writes']
    sites = quartets(d,T)
    rows = d[d['origin']==0]
    return dict(writes=T,active_sha256=book[name]['receipts'][0]['active_sha256'],
                home0=journey(d,T,frozen),home0_bounds=compare(rows,np.full(len(rows),T),frozen),
                four_trigger_origins=len(sites),
                first=None if not sites else dict(origin=int(sites[0][0]['origin']),
                    writes=sites[0]['write'].tolist(),ends=sites[0]['end'].tolist(),
                    plus=sites[0]['plus'].tolist()))


def times(fit):
    """Per-write modular parameters on the selected branch and reference."""
    def convert(x):
        q = np.exp(-TAU*x/GAP)
        return dict(phase=x,modular=x/GAP,log_delay_scale=TAU*x/GAP,
                    delay_ratio=q,cross_ratio=q+2+1/q,central_lag_ratio=q/(1+q)**2)
    return dict(best=convert(fit['theta']),
                outer=[[convert(a),convert(b)] for a,b in fit['outer_radians']])


def run():
    book = json.loads((HERE/'manifest.json').read_bytes())
    keys = [[f'L{l}-{s}' for l,s in BOOKINGS if l==level] for level in (1,2)]
    data = {k:cf.observations(k,book) for k in sum(keys,[])}
    train = cf.fit(np.concatenate([data[k] for k in keys[0]]))
    frozen = train['theta']
    d = np.concatenate([data[k] for k in keys[1]])
    T = np.concatenate([np.full(len(data[k]),book[k]['writes']) for k in keys[1]])
    fit = cf.fit(d,frozen)
    longest = T.max()
    stay = d['stay']
    here = d['origin']==0
    four = [(g[1:],book[k]['writes']) for k in keys[1]
            for g in quartets(data[k],book[k]['writes'])]
    samples = np.concatenate([a for a,_ in four])
    durations = np.repeat([t for _,t in four],3)
    return dict(alpha=ALPHA,window=cf.WINDOW,reference_odds=3,
                L1=times(train),L2=times(fit),
                pooled=compare(d,T,frozen),without_longest=compare(d[T<longest],T[T<longest],frozen),
                stayed=compare(d[stay],T[stay],frozen),home0=compare(d[here],T[here],frozen),
                quartets=compare(samples,durations,frozen),
                panels={k:audit_panel(data[k],k,book,frozen) for k in data})


if __name__ == '__main__':
    report = run()
    (HERE/'modular_clock.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    for k in ('L1','L2','pooled','without_longest','stayed','home0'):
        print(k,report[k])
