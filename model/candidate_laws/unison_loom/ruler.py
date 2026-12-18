"""First active hexagonal loops as directional comparisons of two paths."""
import json

import numpy as np

from ..chime import ports
from ..unison_dwell.read import receive
from .law import HERE, BOOKINGS
from .reader import S, layout

LABELS = (0, 1, 5)


def product(a,b):
    """Quaternion multiplication in the scalar minus i Pauli convention."""
    u, v = a[...,1:], b[...,1:]
    dot = np.sum(u*v, axis=-1, keepdims=True)
    x, y = a[...,:1], b[...,:1]
    return np.concatenate((x*y-dot, x*v+y*u+np.cross(u,v)), axis=-1)


def halves(z, labels):
    w = z[...,None]/2
    q = np.concatenate((np.cos(w), np.sin(w)*ports.M[labels]), axis=-1)
    x = product(q[:,2],product(q[:,1],q[:,0]))
    n = product(q[:,5],product(q[:,4],q[:,3]))
    n[:,1:] *= -1
    return x,n


def settings(info, lo, hi):
    """The design uses opening contrasts and incidence only."""
    mesh = layout(info)
    (faces,ids,rev), = [v for v in mesh.rings if v[1].shape[1]==6]
    labels = mesh.port[ids]
    z = (lo-hi)[ids]*np.where(rev,-1,1)*np.sqrt(S)/2
    x,n = halves(z,labels)
    path = np.array([''.join(str(k) for k in row) for row in labels])
    return dict(x=x,n=n,z=z,phase=z.sum(axis=1),path=path,ids=ids,faces=faces,labels=labels)


def sample(key):
    info,tape,_,receipts = receive(HERE/'records'/key)
    if receipts != json.loads((HERE/'manifest.json').read_text())[key]['receipts']:
        raise ValueError('delivery mismatch')
    data = settings(info,tape['lo'][0],tape['hi'][0])
    re,im = tape['rate'][0,data['faces'],2:].T
    raw = re+1j*im
    corrected = np.exp(.5j*data['phase'])*raw
    return dict(data, raw=raw, y=corrected.real, null=corrected.imag)


def combine(rows):
    return {key:np.concatenate([v[key] for v in rows]) for key in rows[0]}


def contrast(y, base, other):
    delta = base-other
    g = S*(delta@delta)/2
    return [float(g+S*((y-base)@delta)), float(g)]


def linear(y, X, prior):
    """Fixed design, instrument variance 1/S. No fitted noise scale."""
    sv = np.linalg.svd(X,compute_uv=False)
    beta = np.linalg.lstsq(X,y,rcond=None)[0]
    cov = np.linalg.inv(S*X.T@X)
    return dict(fit=beta.tolist(),se=np.sqrt(np.diag(cov)).tolist(),
                singular=sv.tolist(), loss_to_fit=float(S*np.linalg.norm(X@(beta-prior))**2))


def panel(v):
    x,n,y,z,labels = (v[k] for k in ('x','n','y','z','labels'))
    cols = 2*x*n
    base = cols.sum(axis=1)
    X = 2*(x[:,:,None]*n[:,None,:]).reshape(len(x),16)
    result = dict(count=len(y), chi2=S*np.sum((y-base)**2),
                  quadrature_chi2=S*np.sum(v['null']**2),
                  matched=linear(y,cols,np.ones(4)),
                  unconstrained=linear(y,X,np.eye(4).ravel()))
    # Simple alternatives keep the design, phase convention and calibration.
    permutation = [2,1,0,5,4,3]
    xx,nn = halves(z[:,permutation],labels[:,permutation])
    rivals = dict(reverse_order=2*(xx*nn).sum(axis=1),
                  ignore_orientation=2*x[:,0]*n[:,0],
                  no_signal=np.zeros(len(y)))
    # The nuisance mean is fitted here, so only the observed gain applies.
    result["over_fitted_constant"] = contrast(y,base,np.full(len(y),y.mean()))[0]
    for i in range(4):
        rivals[f'omit_{i}'] = base-cols[:,i]
    result['gain'] = {k:contrast(y,base,w) for k,w in rivals.items()}
    # A rank-deficient bilinear alternative can re-fit all other coefficients.
    # Conditional separation of the nominal mean from the whole class:
    # ||X vec(I-B)|| >= sigma_min(X)||I-B||_F >= sigma_min(X).
    result['rank3_expected_lower'] = S*result['unconstrained']['singular'][-1]**2/2
    # Upper hemisphere. Keep every preparation on this chart.
    use = x[:,0]>0
    h = x[use,0]
    observed = y[use]
    expected = base[use]
    r2 = 1-h*h
    ref = 2*n[use,0]
    section = dict(count=len(h), median_radius=float(np.median(np.sqrt(r2))))
    for name,prev in [('constant',1.), ('squared',h*h), ('stretch',np.sqrt(1+r2))]:
        section[name] = contrast(observed,expected,expected+ref*(prev-h))
    # Estimate the size of the radial departure from constant height, with
    # the three transverse gains and the reference gain also free.
    section['shape'] = linear(observed,np.column_stack([ref,ref*(h-1),cols[use,1:]]),np.ones(5))
    result['chart'] = section
    return result


def run():
    data = {f'L{l}-{s}':sample(f'L{l}-{s}') for l,s in BOOKINGS}
    book = json.loads((HERE/'manifest.json').read_text())
    longest = max(data,key=lambda k:book[k]['writes'])
    out = dict(omit=longest, counts={k:len(t['y']) for k,t in data.items()})
    for name,l in [('L1',1),('L2',2),('shorter',2)]:
        keys = [k for k in data if k.startswith(f'L{l}-') and (name!='shorter' or k!=longest)]
        out[name] = panel(combine([data[k] for k in keys]))
    return out


if __name__ == '__main__':
    out = run()
    (HERE/'ruler.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    for key in ('L1','L2','shorter'):
        v = out[key]
        print(key,v['count'],v['chi2'],v['quadrature_chi2'],v['rank3_expected_lower'])
        print(np.round([v['matched']['fit'],v['matched']['se']],3))
        print({k:round(x[0],2) for k,x in v['gain'].items()})
        print(v['chart'])
