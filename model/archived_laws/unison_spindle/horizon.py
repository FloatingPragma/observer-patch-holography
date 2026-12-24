"""Incoming horizon memory and tests of a missing spatial derivative."""
from math import ceil, sqrt
import json

import numpy as np
from scipy.linalg import cholesky, solve_triangular
from scipy.stats import chi2

from . import boundary, thermal
from .clock import HERE

K = boundary.CURVATURE['hand']
NGRID = 256


def tensors(w):
    """Frobenius orthonormal basis, in the order of the recorded quadrupoles."""
    a,b,c,d,e = w.T/sqrt(2)
    z = e/sqrt(3)
    return np.array([[d-z,a,c],[a,-d-z,b],[c,b,2*z]]).transpose(2,0,1)


def axes(resolution):
    x = (2*np.arange(resolution)+1)/resolution-1
    a,b = np.meshgrid(x,x)
    y = np.stack([np.ones_like(a),a,b],axis=-1).reshape(-1,3)
    u = np.concatenate([np.roll(y,j,axis=1) for j in range(3)])
    return u/np.linalg.norm(u,axis=1)[:,None]


def monomials(axes):
    x,y,z = axes.T
    return np.column_stack([x*x,y*y,z*z,2*x*y,2*x*z,2*y*z])


def packed(A):
    return A[..., [0,1,2,0,0,1], [0,1,2,1,2,2]]


def direction(x, y, grid):
    """Lower bound a quartic on all unoriented spatial axes."""
    g = x.T@x
    q = tensors(y)
    q2 = (q@q).sum(0)
    fixed = float(np.linalg.eigvalsh(g+1.5*q2)[0])
    A = g + 2*q2
    flat = packed(q)
    gram = flat.T@flat
    values = grid@packed(A)-2*np.sum((grid@gram)*grid,axis=1)
    best = float(np.min(values))
    # The minimizing unit vector has a radial ambient gradient. The
    # chordal distance to a mesh direction is at most sqrt(2)/NGRID.
    N = round(sqrt(len(grid)/3))
    allowance = float((2*np.linalg.eigvalsh(A)[-1]+16*np.trace(q2))*2/N**2)+1.e-7
    lower = max(0.,best-allowance)
    return dict(rank=len(x), dipole=float(np.linalg.eigvalsh(g)[0]),
                zero=fixed, zero_tail=float(chi2.sf(fixed,4*len(x))),
                best=best, allowance=allowance, lower=lower,
                any_tail=float(chi2.sf(lower,3*len(x))))


def templates(trace, degree, rate):
    """Remove a possible homogeneous solution before constructing the template."""
    if rate is None:
        F = trace
    else:
        index = np.arange(len(trace))
        if rate==0.:
            v = index/index[-1]
        else:
            # The same span as 1,exp(-Kt),exp(-2Kt) even for slow expansion.
            v = np.expm1(-rate*index)/np.expm1(-rate*index[-1])
        F = np.column_stack([v[:,None]**np.arange(degree+1),trace])
    U,R = np.linalg.qr(F)
    if min(abs(np.diag(R)))<1.e-9 or U.shape[1]!=F.shape[1]:
        raise ArithmeticError('degenerate time basis')
    return U[:,-trace.shape[1]:]


def observations(v):
    closing = v['close'][:-1]
    opening = v['opening'][1:]
    pairs = (closing+opening)/sqrt(6)
    control = (closing-opening)/sqrt(6)
    template = np.cumsum(v['j']-v['loop'],axis=0)[:-1]
    return pairs,control,template


def local(v, grid):
    y,null,t = observations(v)
    tests = {}
    for name,rate in dict(quiet=None,**boundary.CURVATURE).items():
        columns = [templates(t,j,rate).T@y[:,p]
                   for j,p in enumerate(thermal.BANDS,1)]
        tests[name] = direction(*columns,grid)
    tests['unprojected'] = direction(y[:,:3],y[:,3:],grid)
    U = templates(t,1,None)
    tests['cancel'] = direction(U.T@null[:,:3],U.T@null[:,3:],grid)
    return tests


def dipole(data, width=1, cancel=False):
    arrays = []
    for row in data.values():
        v = observations(row)[int(cancel)]
        n = len(v)//width
        arrays.append(v[:n*width,:3].reshape(n,width,3).sum(1)/sqrt(width))
    y = np.vstack(arrays)
    values = np.linalg.eigvalsh(y.T@y)
    return dict(n=len(y), spectrum=values.tolist(), upper=float(chi2.sf(values[0],len(y))))


def bundle(a):
    return dict(raw=dipole(a), four=dipole(a,4), cancel=dipole(a,4,True))


def propagate(degree, rate, radius, t, length, points=32):
    """Retarded map from the net impulse in each unit interval to r times phi."""
    if degree not in (1,2):
        raise ValueError('only the dipole and quadrupole are read')
    if not 0 < radius or rate<0 or t-radius < -1.e-12 or t+radius > length+1.e-12:
        raise ValueError('outside observed interval')
    j = np.arange(length)
    lo,hi = np.maximum(j,t-radius),np.minimum(j+1,t+radius)
    size = np.maximum(0.,hi-lo)
    ab, wt = np.polynomial.legendre.leggauss(points)
    # The profile 30 s²(1-s)² on 0..1 integrates to one. Its first
    # derivative vanishes at the join, so the central gradient is continuous.
    v = .5*((lo+hi)[:,None]+size[:,None]*ab)
    v[size==0.] = t
    s = v-j[:,None]
    if rate:
        c = 2*np.expm1(rate*(t-v-radius))/np.expm1(-2*rate*radius)-1
    else:
        c = (v-t)/radius
    kernel = c if degree==1 else (3*c**2-1)/2
    return .5*size*((kernel*(30*s*s*(1-s)**2))@wt)


def interior(v, rate, radius):
    """Two actual reconstructions. Every delayed window ends on a local write."""
    T = len(v['close'])
    end = np.arange(ceil(2*radius), T+1)
    if not len(end):
        return None
    out = []
    diff = np.eye(T)-np.eye(T,k=-1)
    for degree,p in enumerate(thermal.BANDS,1):
        k,alpha = v['k'][p][0],v['alpha'][p][0]
        force = v['j'][:,p]-v['loop'][:,p]
        rows = np.array([propagate(degree,rate,radius,i-radius,T) for i in end])
        electric = rows@diff
        a,b = rows@force, electric@v['close'][:,p]
        V = 3*(electric@electric.T+alpha*(k/3)**2*rows@rows.T)
        z = solve_triangular(cholesky(V,lower=True),a-b,lower=True)
        out.append(dict(degree=degree,n=z.size,chi2=float(np.sum(z*z)),
                        first_impulse=a[0].tolist(), first_electric=b[0].tolist(),
                        sigma_difference=float(sqrt(V[0,0]))))
    n = sum(r['n'] for r in out)
    cost = sum(r['chi2'] for r in out)
    return dict(first_end=int(end[0]),last_end=T,bands=out,n=n,chi2=cost,upper=float(chi2.sf(cost,n)))


def report():
    manifest = json.loads((HERE/'manifest.json').read_bytes())
    records = {k:boundary.read(k,v) for k,v in manifest.items()}
    large = {k:d for k,d in records.items() if k.startswith('L2')}
    grid = monomials(axes(NGRID))
    tests = {k:local(v,grid) for k,v in large.items()}
    grouped = dict(all=bundle(large), shorter=bundle({k:v for k,v in large.items() if k!='L2-6093'}))
    individual = {k:bundle({k:v}) for k,v in large.items()}
    views = {k:{name:interior(v,rate,1.) for name,rate in boundary.CURVATURE.items()}
             for k,v in records.items()}
    return dict(gradient=tests, pooled=grouped, single=individual, views=views)


if __name__ == '__main__':
    data = report()
    (HERE/'horizon.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    for key,d in data['gradient'].items():
        print(key,*[(nm,round(r['lower'],2),float('%.3g'%r['any_tail'])) for nm,r in d.items()])
    for key,d in data['views'].items():
        print(key,*[round(v['upper'],4) for v in d.values()])
