"""Bound the total optical interval after the first Loom kick, before reading any sign."""
from hashlib import sha256
import json

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.stats import chi2

from . import clock_fit as cf, local_optical as op, reader
from .gap_clock import HASH
from .travel import KEYS

GRID = 2**32
SIGMA = 4.
WIDTHS = (1, 2, 3, 5, 8, 12)
RATES = (1, 2, 4, 8)


def check_filter(C, first, rest, force):
    """Integer seam weights. Every corner must pay for its later terms separately."""
    if (C.dtype != np.int64 or first.dtype != np.int64 or rest.dtype != np.int64
            or not np.isin(C, [-1,0,1]).all() or np.max(abs(C).sum(0)) > 6):
        raise ValueError('invalid incidence or filter')
    if min(first.min(),rest.min()) < -2**45 or max(first.max(),rest.max()) > 2**45:
        raise ValueError('filter overflow')
    a = first@C
    b = abs(rest@C).max(axis=0)
    # force is a signed lower magnitude bound. Compare to its exact dyadic value.
    for x,y,z in zip(a,b,force,strict=True):
        n,d = float(z).as_integer_ratio()
        if int(x)*n <= int(y)*d:
            raise ValueError('unfunded corner')


def weights(B, force, guide, width):
    """Use only the first contrasts and the closing guide to choose seam weights."""
    C = np.sign(B).astype(np.int64)
    s = op.orientation(C)
    M = C*s
    # Invert the incidence on centred corner vectors. The inverse is only
    # a proposal mechanism. Check the actual filter after rounding.
    inverse = np.linalg.pinv(M.T@M,hermitian=True)
    label = np.sign(s*force)
    v = label-label.mean()
    cap = abs(v*force)
    if min(cap) <= 0:
        raise ValueError('need both force signs')
    smooth = gaussian_filter1d((guide@M)@inverse,width,axis=0)
    w = np.sign(np.diff(smooth,axis=0))
    w -= (w@cap/cap.sum())[:,None]
    w *= (.9999*cap)/np.maximum(1.,np.max(abs(w),axis=1,keepdims=True))
    def quantize(x):
        if not np.all(abs(x)<4096):
            raise ArithmeticError('unstable weights')
        return np.rint(GRID*x).astype(np.int64)
    # Round the corner coefficients before taking differences. The dyadic
    # weights then annihilate all gradient directions exactly.
    first,rest = M@quantize(inverse@v),quantize(w@inverse.T)@M.T
    check_filter(C,first,rest,force)
    return first/GRID,rest/GRID


def noise_limit(B, opening, closing):
    """Estimate a common noise scale inside the loop subspace per history."""
    C = np.sign(B)
    # Omit the redundant column. QR gives orthonormal directions in the
    # loop space, independently of any measured value of the meters.
    Q,tri = np.linalg.qr(C[:,1:])
    if np.min(abs(np.diag(tri))) < .01 or np.max(abs(C-Q@(Q.T@C))) > 1.e-10:
        raise ValueError('incomplete loop span')
    residual = (opening[1:]-closing[:-1])@Q
    norm = float(np.sum(residual**2)/6)
    size = int(residual.size)
    limit = float(np.sqrt(norm/chi2.ppf(.0005,size))+1.e-8)
    return dict(square=norm,df=size,sd_ratio=limit)


def meter(first, rest, test, scale=1.):
    """Two one-sided Gaussian limits. No independence between the two is needed."""
    coeff = -np.diff(rest,axis=0,prepend=np.zeros_like(rest[:1]),append=np.zeros_like(rest[:1]))
    a = float(first@test[0])
    b = float(np.sum(coeff*test))
    sa = float(scale*np.sqrt(3)*np.linalg.norm(first))
    sb = float(scale*np.sqrt(3)*np.linalg.norm(coeff))
    high = a+SIGMA*sa+1.e-7
    low = b-SIGMA*sb-1.e-7
    # If the first bound is nonpositive the construction already fails
    # its sign check. Report no positive lower bound in either failure case.
    ratio = low/(2.4*high) if high > 0 and low > 0 else 0.
    return dict(first=a,first_se=sa,later=b,later_se=sb,ratio=ratio,
                duration=float(np.log1p(1/ratio)+1.e-8) if ratio else None)


def electric(data, force):
    _,_,_,j,o,c,_,B = data
    cumulative = j[:-1].cumsum(axis=0)
    guide = cumulative-c[:-1]
    test = cumulative-o[1:]
    noise = noise_limit(B,o,c)
    panel = {}
    for k in WIDTHS:
        v,w = weights(B,force,guide,k)
        panel[str(k)] = meter(v,w,test)
        if k==2:
            noise['duration'] = meter(v,w,test,noise['sd_ratio'])['duration']
    return panel,noise


def cycle_lengths(x):
    """First-write closed exchanges. The offsets cancel around each cycle."""
    successor = dict(zip(x['origin'],x['end'],strict=True))
    if (len(successor) != len(x) or set(successor) != set(successor.values())
            or np.any(x['write'] != 1) or np.any(x['age'] != 1)):
        raise ValueError('not a first-write permutation')
    lengths = {}
    for start in successor:
        if start in lengths:
            continue
        cycle = [start]
        while successor[cycle[-1]] != start:
            cycle.append(successor[cycle[-1]])
        lengths.update(dict.fromkeys(cycle,len(cycle)))
    return np.array([lengths[h] for h in x['origin']])


def projection(x, cap, error=0.):
    """Project the reference onto the allowed probability interval for each hand."""
    p = cf.plus(x,np.pi/6)
    if cap is None:
        return p,p.copy()
    if np.any(np.asarray(cap) < 0) or error < 0:
        raise ValueError('invalid angle or detector allowance')
    cap = np.minimum(cap,np.pi/6)
    a,b = cf.plus(x,0.),cf.plus(x,cap)
    c = x['cross']
    lo = np.where(np.angle(-c)%(2*np.pi)<=cap,x['offset']-abs(c),np.minimum(a,b))
    hi = np.where(np.angle(c)%(2*np.pi)<=cap,x['offset']+abs(c),np.maximum(a,b))
    slack = error+1.e-9
    return p,np.clip(p,lo-slack,hi+slack)


def score(x, duration, factor, error=0.):
    cap = None if duration is None else factor*duration*np.log(3)/(2*np.pi)
    p,q = projection(x,cap,error)
    if not ((p>0)&(p<1)&(q>0)&(q<1)).all():
        raise ValueError('singular analyser')
    log = np.where(x['plus'],np.log(p/q),np.log((1-p)/(1-q)))
    return float(log.sum()-1.e-7)


def booking(key, manifest):
    folder = op.HERE/'records'/key
    for name in ('home.json','versions.npz','pass.npz'):
        if sha256((folder/name).read_bytes()).hexdigest() != manifest[key]['files'][name]:
            raise ValueError('changed settlement')
    data = op.packet(key)
    info,_,_,j,*_ = data
    panel,noise = electric(data, op.first_force(key))
    upper = panel['2']['duration']
    x = cf.observations(key,manifest,stop=1,independent=True)
    load = np.asarray(info['initial_loads'])-1
    closing = load.copy()
    left,right = reader.layout(info).pair.T
    np.add.at(closing,left,j[0].astype(int))
    np.add.at(closing,right,-j[0].astype(int))
    charge = closing[x['end']] != 0
    if not np.array_equal(load[x['origin'][charge]],closing[x['end'][charge]]):
        raise ValueError('broken charge route')
    lengths = cycle_lengths(x)
    groups = {'all':x,'retained':x[charge]}
    by_end = dict(zip(x['end'],lengths,strict=True))
    def hand(rows):
        scale = np.array([by_end[h] for h in rows['end']])
        return ({str(k):score(rows,upper,k) for k in RATES}
                | {'one_percent':score(rows,upper,1,.01)}
                | {'offset_'+str(k):score(rows,upper,k*scale) for k in RATES}
                | {'paired':score(rows,noise['duration'],scale)})
    return dict(electric=panel, noise=noise, counts={k:len(rows) for k,rows in groups.items()},
                hand={k:hand(rows) for k,rows in groups.items()})


def run():
    raw = (op.HERE/'manifest.json').read_bytes()
    if sha256(raw).hexdigest() != HASH:
        raise ValueError('unknown archive')
    manifest = json.loads(raw)
    runs = {k:booking(k,manifest) for k in KEYS}
    pooled = {tag:{f:sum(v['hand'][tag][f] for v in runs.values()) for f in panel}
              for tag,panel in runs[KEYS[0]]['hand'].items()}
    return dict(runs=runs,pooled=pooled)


if __name__ == '__main__':
    print(json.dumps(run(), indent=2, allow_nan=False))
