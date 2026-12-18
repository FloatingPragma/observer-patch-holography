"""Two transverse profiles and a conditional Maxwell field from Loom receipts."""
from dataclasses import dataclass
import json

import numpy as np
from scipy.linalg import eigh, solve_triangular
from scipy.stats import chi2

from . import balance, surface
from .latency import packet
from .law import BOOKINGS, HERE

KEYS = [f'L{l}-{b}' for l,b in BOOKINGS]
BANDS = dict(gradient1=slice(3), gradient2=slice(3,8),
             circulation1=slice(8,11), circulation2=slice(11,16))


def unit(x):
    return x/np.linalg.norm(x,axis=-1,keepdims=True)


def quadrupoles():
    axes = np.eye(3)
    pair = axes[:,None,:]+axes[None,:,:]
    # Polarize the homogeneous forms corresponding to surface.harmonics.
    def forms(x):
        return surface.harmonics(unit(x))[:,3:]*(x*x).sum(axis=1)[:,None]
    d = forms(axes)
    A = (forms(pair.reshape(-1,3)).reshape(3,3,5)-d[:,None,:]-d[None,:,:])/2
    return A.transpose(2,0,1)


A = quadrupoles()


def sky(n):
    """Columns are mean-square-one tangent vector harmonics at each unit bearing."""
    base = np.sqrt(1.5)*np.eye(3)+np.zeros((len(n),3,3))
    grad = np.concatenate((base, np.sqrt(2/3)*(n@A).transpose(1,0,2)),axis=1)
    pol = grad-n[:,None,:]*np.sum(n[:,None,:]*grad,axis=2,keepdims=True)
    return np.concatenate((pol, np.cross(n[:,None,:],pol)),axis=1)


def instrument(info):
    x = surface.chart(info['faces']).xyz
    homes = unit(x[np.array(info['faces'])].sum(axis=1))
    D,_ = balance.design(info)
    eig,U = eigh(D@D.T)
    if eig[1]<1.e-6 or eig[9]-eig[8]<1.e-6:
        raise ValueError('ambiguous gradient band')
    target = surface.harmonics(homes)
    for i,j in [(1,4),(4,9)]:
        if np.ptp(eig[i:j])>1.e-10:
            raise ValueError('split home multiplet')
        u,_,vh = np.linalg.svd(U[:,i:j].T@target[:,i-1:j-1])
        U[:,i:j] = U[:,i:j]@u@vh
    V = U[:,1:9]/np.sqrt(eig[1:9])
    fr = surface.frame(info)
    W = np.column_stack((D.T@V,fr['P']))
    mid, tangent = unit(abs(D).T@homes), unit(D.T@homes)
    sample = np.einsum('eij,ej->ei',sky(mid),tangent)
    matches = (W*sample).sum(axis=0)/np.linalg.norm(sample,axis=0)
    if min(matches[:8])<=0 or np.any(matches[8:]*matches[8]<=0):
        raise ValueError('inconsistent handedness')
    W[:,8:] *= np.sign(matches[8])
    np.testing.assert_allclose(W.T@W,np.eye(16),atol=2.e-12)
    roots = np.flatnonzero(fr['M']<1)
    if len(roots)!=12:
        raise ValueError('missing original directions')
    return W,V,roots,x[roots],matches


@dataclass
class Reading:
    key: str
    roots: np.ndarray
    n: np.ndarray
    align: np.ndarray
    closing: np.ndarray
    opening: np.ndarray
    gains: np.ndarray
    forecast: np.ndarray
    var: np.ndarray

    @property
    def paired(self):
        return np.vstack(((self.closing[:-1]+self.opening[1:])/2,self.closing[-1]))

    @property
    def sd(self):
        return np.sqrt(np.r_[np.full(len(self.closing)-1,0.5),1.]/balance.S)


def read(key):
    info,tape,signs,j,o,c,z,B = packet(key)
    W,V,roots,n,matches = instrument(info)
    # Only gains and recorded ring quadratures contribute to these predictions.
    gains = np.cumsum(j@W,axis=0)
    kick = -balance.H*B.T@W
    var = balance.ALPHA/balance.S*(kick.T@kick)
    np.testing.assert_allclose(kick[:,:8],0.,atol=2.e-13)
    var[:8,:] = var[:,:8] = 0.  # DC = 0
    np.testing.assert_allclose(var,np.diag(np.diag(var)),atol=2.e-13)
    forecast = gains+np.cumsum(z@kick,axis=0)
    # Independent check from end loads only.
    _,_,_,q,delta,*_ = balance.observations(info,tape,signs)
    np.testing.assert_allclose((q+delta)@V,forecast[:,:8],atol=2.e-12)
    return Reading(key,roots,n,matches,c@W,o@W,gains,forecast,np.diag(var))


def statistic(x,k):
    return dict(df=int(k),chi2=float(x),upper=float(chi2.sf(x,k)))


def check(d):
    t = len(d.closing)
    L = np.tri(t)
    out = {}
    total = 0.
    for name,b in BANDS.items():
        if np.ptp(d.var[b])>2.e-12:
            raise ValueError('unequal loop noise')
        cov = np.diag(d.sd**2)+d.var[b][0]*(L@L.T)
        err = solve_triangular(np.linalg.cholesky(cov),
                               d.paired[:,b]-d.forecast[:,b],lower=True)
        total += np.sum(err**2)
        noise = d.sd[:,None]
        out[name] = dict(predict=statistic(np.sum(err**2),err.size),
                         absent=statistic(np.sum((d.paired[:,b]/noise)**2),err.size))
        if name.startswith('circulation'):
            r = (d.paired[:,b]-d.gains[:,b])/noise
            out[name]['no_loop'] = statistic(np.sum(r*r),r.size)
    out['paired'] = statistic(total,16*t)
    diff = (d.closing[:-1]-d.opening[1:])*np.sqrt(balance.S/2)
    out['difference'] = statistic(np.sum(diff**2),diff.size)
    opening = d.opening[0]*np.sqrt(balance.S)
    out['opening'] = statistic(opening@opening,16)
    out['both'] = statistic(total+np.sum(diff**2)+opening@opening,32*t)
    return out


def span(x):
    u,s,_ = np.linalg.svd(x,full_matrices=False)
    return u[:,s>1.e-10]


def line(y,template=None):
    """Bound the tail along the unknown true normal under a fixed polarization."""
    if template is not None:
        y = span(template).T@y
    # Tangent vectors in R³ have a third, identically zero, singular value.
    return statistic(np.linalg.svd(y,compute_uv=False)[1]**2,len(y))


def directions(d):
    out = []
    for index,b in zip(d.roots,sky(d.n),strict=True):
        scale = np.sqrt(8)*d.sd[:,None]
        y,p = d.paired@b/scale,d.forecast@b/scale
        out.append(dict(root=int(index),template=line(y,p),electric=line(y),
                        split=line(d.opening[1:]@b*np.sqrt(balance.S/8),
                                   d.closing[:-1]@b)))
    return out


def central(y):
    """Fields and integrated spatial derivatives in the order E, B."""
    def tensor(a,b):
        # Column j of the skew term is -sqrt(1/6) e_j cross b.
        return (-2/(5*np.sqrt(6))*np.einsum('tk,kij->tij',a,A)
                -np.cross(np.eye(3),b[:,None,:]).transpose(0,2,1)/np.sqrt(6))
    p,q,r,s = np.split(y,[3,8,11],axis=1)
    centre = np.sqrt(2/3)*np.column_stack((p,-r))
    return centre,np.stack((tensor(q,r),tensor(-s,p)),axis=1)


def axis(d):
    """Integrated gradients from the zero opening. One common missing dimension."""
    y = d.paired/d.sd[:,None]
    proj = span(d.forecast/d.sd[:,None])
    def score(a):
        grad = central(a)[1].reshape(-1,3)
        return statistic(np.linalg.svd(grad,compute_uv=False)[-1]**2*15/4,6*len(a))
    return dict(template=score(proj.T@y),electric=score(y),
                split=score(span(d.closing[:-1]).T@d.opening[1:]*np.sqrt(balance.S)))


def upper(s,r):
    """Positive-part bound using the extreme weights (2,1,0)."""
    if s<=6*r:
        return 1.
    # 2 chi2(2r) + chi2(2r) is a mixture of chi2(4r+2j).
    # For scale 2, E[(Z-h)+] = df P(Z_df+2>h) - h P(Z_df>h).
    from scipy.stats import nbinom
    h = max(0.,s-8)
    N = 4*r+400
    j = np.arange(N+1)
    k = 4*r+2*j
    val = nbinom.pmf(j,r,.5)@(k*chi2.sf(h,k+2)-h*chi2.sf(h,k))
    rest = 4*r*nbinom.sf(N,r,.5)+2*r*nbinom.sf(N-1,r+1,.5)
    return float(min(1.,(val+rest)/(s-h)))


def moving(y,templates):
    """Test invariance under any constant spacetime translation direction."""
    y = span(templates).T@y if templates is not None else y
    f,g = central(y)
    X = np.column_stack((f.ravel()*np.sqrt(1.5),g.reshape(-1,3)*np.sqrt(4.5)))
    s = float(np.linalg.svd(X,compute_uv=False)[-1]**2)
    return dict(rank=len(y),minimum=s,upper=upper(s,len(y)),
                extra_variance_10pct=upper(s/1.1,len(y)))


def boosts(d):
    scale = d.sd[:,None]
    y = d.paired/scale
    # Remove a constant offset (including a possible unknown initial field).
    R = np.linalg.qr(1/scale,mode='complete')[0][:,1:].T
    return dict(full=moving(y,d.forecast/scale),transfers=moving(y,d.gains/scale),
                offset=moving(R@y,R@(d.forecast/scale)),
                electric=moving(y,None),
                closing=moving(d.closing*np.sqrt(balance.S),d.forecast),
                opening=moving(d.opening[1:]*np.sqrt(balance.S),d.forecast[:-1]))


def combine(items):
    return statistic(sum(i['chi2'] for i in items),sum(i['df'] for i in items))


def run():
    rows = {}
    for key in KEYS:
        d = read(key)
        rows[key] = dict(writes=len(d.closing),alignment=d.align.tolist(),
                         fit=check(d),directions=directions(d),axis=axis(d),moving=boosts(d))
    result = dict(histories=rows)
    for level in ['L1','L2','both']:
        sel = [v for k,v in rows.items() if level=='both' or k.startswith(level)]
        result[level] = summary = {}
        for name in ('opening','difference','paired','both'):
            summary[name] = combine([r['fit'][name] for r in sel])
        for name in BANDS:
            summary[name] = {j:combine([r['fit'][name][j] for r in sel])
                             for j in sel[0]['fit'][name]}
        for method in ('template','electric','split'):
            summary[method] = dict(
                lines=sum(a[method]['upper']<.05/96 for r in sel for a in r['directions']),
                axes=sum(r['axis'][method]['upper']<.05/8 for r in sel))
    return result


if __name__=='__main__':
    doc = run()
    (HERE/'maxwell_sky.json').write_text(json.dumps(doc,indent=2,allow_nan=False)+'\n')
    print(doc['both'])
    for key,r in doc['histories'].items():
        print(key,r['writes'], r['fit']['both']['upper'],
              [sum(i[m]['upper']<.05/96 for i in r['directions']) for m in r['axis']],
              [round(v['upper'],7) for v in r['axis'].values()])
