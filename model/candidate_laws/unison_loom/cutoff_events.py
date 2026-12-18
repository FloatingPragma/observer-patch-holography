"""Place active Loom appointments using the received address lists alone."""
import json

import numpy as np
from scipy.optimize import minimize
from scipy.sparse import coo_matrix
from scipy.spatial import ConvexHull

from . import cutoff_atlas as atlas, cutoff_response as response, phase_copies
from .cutoff_paths import HERE, KEYS, archive
from .phase_records import read

UNIT = 1000000
PERIOD = 840000
N, SEAM, LOOP = 320, 320, 800


def edges(d):
    """A write begins at offset 0. The third column counts crossed boundaries."""
    owner,_ = phase_copies.holders(d.mesh)
    e,f = np.nonzero(d.C)
    h,r = np.nonzero(owner)
    appointments = np.full((N,3),-1)
    for k,(u,v) in enumerate(d.mesh.pair):
        appointments[[u,v],d.mesh.slot[k]] = SEAM+k
    if appointments.min()<0:
        raise ValueError('missing appointment')
    a = np.arange(N)
    path = np.column_stack([a,appointments,a])
    def link(i,j,t):
        return np.column_stack([i,j,np.full(len(i),t)])
    return dict(hands=np.vstack([link(path[:,k],path[:,k+1],int(k==3)) for k in range(4)]),
                update=link(e+SEAM,f+LOOP,1),force=link(f+LOOP,e+SEAM,0),
                copies=link(h+LOOP,r,1),parents=link(*d.mesh.pair.T,1))


def matrix(n,i,j):
    rows = np.repeat(np.arange(len(i)),2)
    cols = np.column_stack([i,j]).ravel()
    return coo_matrix((np.tile([-1.,1.],len(i)),(rows,cols)),shape=(len(i),n)).tocsr()


def fit(d,opposite,reference):
    """Numerical search only. Each rounded answer needs a separate exact check."""
    x = reference*.24
    owner,_ = phase_copies.holders(d.mesh)
    b = PERIOD/UNIT
    y = np.vstack([x,x[d.mesh.pair].mean(1),owner@x/owner.sum(1)[:,None]])
    z = np.column_stack([y,np.repeat([0.,.55*b,.18*b],[N,len(d.mesh.pair),len(owner)])])
    i,j,t = np.vstack(list(edges(d).values())).T
    M = matrix(len(z),i,j)
    a = np.flatnonzero(np.arange(N)<opposite)
    A = matrix(len(z),a,opposite[a])

    def objective(u):
        p = u.reshape(-1,4)
        delta = M@p
        dt = t*b+delta[:,3]
        length = np.sqrt(np.sum(delta[:,:3]**2,axis=1)+1.e-18)
        e = np.maximum(length-dt+.0005,0)
        g = M.T@np.column_stack([delta[:,:3]*(e/length)[:,None],-e])
        op = (A@p)[:,:3]
        l0 = np.linalg.norm(op,axis=1)
        r = np.minimum(l0-2.005,0)
        g[:,:3] += A.T@(op*(r/l0)[:,None])
        neg = np.minimum(p[N:,3]-.001,0)
        g[N:,3] += neg
        g[:N,3] = 0
        return neg@neg+np.sum(e*e)+np.sum(r*r),2*g.ravel()

    result = minimize(objective,z.ravel(),jac=True,method='L-BFGS-B',
                      options=dict(maxiter=850,ftol=1.e-14,gtol=1.e-8))
    return np.rint(result.x.reshape(-1,4)*UNIT).astype(np.int64)


def certify(d,opposite,p):
    if (p.shape!=(962,4) or p.dtype!=np.int64 or np.max(abs(p))>10*UNIT
            or np.any(p[:N,3]) or p[N:,3].min()<=0 or p[N:,3].max()>=PERIOD):
        raise ValueError('invalid space or time coordinate')
    stats = {}
    for kind,links in edges(d).items():
        i,j,t = links.T
        delta = p[j]-p[i]
        dt = t*PERIOD+delta[:,3]
        square = np.sum(delta[:,:3]**2,axis=1)
        if np.any(dt<=0) or np.any(dt**2<=square):
            raise ValueError('out of reach '+kind)
        stats[kind] = [len(i),int((dt**2-square).min())]
    x = p[:N,:3]
    radius = np.sum((x-x[opposite])**2,axis=1)
    if radius.min()<=(2*UNIT)**2 or len(np.unique(x,axis=0))!=N:
        raise ValueError('opposite reached or repeated home')
    Z = response.routes(d)
    W = response.shortest_path(np.minimum(Z,Z.T)==1,unweighted=True,directed=False)
    if W[np.arange(N),opposite].min()<3:
        raise ValueError('opposite shortcut')
    for q,initial in [(999,UNIT),(1000,UNIT),(1001,PERIOD)]:
        k = len(d.stock)-1
        if not PERIOD*1000**k<=initial*q**k<=UNIT*1000**k:
            raise ValueError('period out of range')
    full = (Z==1)&(Z.T>2)
    return dict(links=stats,least_squared=int(radius.min()),shortcuts=int(full.sum()),
                hull=sorted(ConvexHull(x).vertices.tolist()),
                reverse_contact=int(np.sum(W<np.minimum(Z,Z.T))))


def run():
    reference = json.loads((HERE/'cutoff_atlas.json').read_bytes())
    opposite = np.array(json.loads((HERE/'cutoff_dimension.json').read_bytes())['certificate']['opposite'])
    out = {}
    for key in KEYS:
        d = read(key)
        _,D,_ = archive(key)
        if not np.array_equal(atlas.calibrate(D,atlas.wider(KEYS[0]))[0],reference['sites']):
            raise ValueError('chart changed')
        p = fit(d,opposite,np.array(reference['sites'])/reference['unit'])
        info = certify(d,opposite,p)
        out[key] = dict(info,sites=p.tolist())
        print(key,info['links'],info['shortcuts'],len(info['hull']),0 in info['hull'],flush=True)
    return out


if __name__=='__main__':
    doc = run()
    (HERE/'cutoff_events.json').write_text(json.dumps(doc,separators=(',',':')).replace('],[','],\n[')+'\n')
