"""Condition a measurement of an optical step on four other calibrations."""
from dataclasses import replace
import json
import numpy as np

from . import local_rate as lr, local_rate_trial as trial
from .local_rate import cn,reader,pr,HERE,BOOKINGS

NAMES = ['period','factor','common_period','common_factor','preparation']


def coefficients(s,P):
    zero,one = np.zeros_like(s),np.ones_like(s)
    # Log weight gradients, ordered as in NAMES. Average drift, not its log.
    b = np.array([-s,-s,one,one,zero])
    r = np.array([-s,s,one,-one,zero])
    return b,r


def nonlinear(src,field,x,other=False):
    s,P,_ = field
    b,r = coefficients(s,P)
    calibrated = replace(src,first=np.exp(x[4])*src.first)
    return trial.forecast(calibrated,np.exp(x@b),P@np.exp(x@r),other=other)


def product(x,y):
    return np.concatenate([(x[0]@y[0])[None],x[1:]@y[0]+x[0]@y[1:]])


def responses(m,U,db):
    """Value and first derivatives of both block traces and the force."""
    S = len(U)
    traces = np.zeros((S,m.corners,4))
    G = np.zeros_like(U)
    for faces,edges,rev in m.rings:
        v = U[:,edges]
        v[:,rev] = reader.adjoint(v[:,rev])
        eye = np.zeros_like(v[:,:,0])
        eye[0] = np.eye(5)
        prefix = [eye]
        for a in range(edges.shape[1]):
            prefix.append(product(v[:,:,a],prefix[-1]))
        loop = prefix[-1]
        traces[:,faces] = cn.channels(loop.reshape(-1,5,5)).reshape(S,len(faces),4)
        suffix = eye
        for a in reversed(range(edges.shape[1])):
            rest = product(prefix[a],suffix)
            step = v[:,:,a]
            V = np.where(rev[:,a,None,None],-product(step,rest),product(rest,step))
            if db is not None:
                V[1:] += db[:,faces,None,None]*V[0]
            # A seam can occur twice at one traversal index.
            for j in range(S):
                np.add.at(G[j],edges[:,a],V[j]*(6/edges.shape[1]))
            suffix = product(suffix,step)
    return traces,lr.project(G)


def central(E):
    return E[:,:,:3,:3].trace(axis1=-2,axis2=-1).imag


def derivatives(src,field):
    m = reader.layout(src.info)
    s,P,_ = field
    db,dr = coefficients(s,P)
    dd = dr@P.T
    H = pr.ports.H[m.port]
    U = np.zeros((1+len(NAMES),len(H),5,5),complex)
    U[0] = reader.pulses(H,src.first)
    U[-1] = U[0]@(H*(1j*src.first[:,None,None]))
    E = np.zeros_like(U)
    out = []
    for t,j in enumerate(src.gain,1):
        loops,G = responses(m,U,db if t==3 else None)
        opening = central(E)
        E -= G/3
        E[0] += j[:,None,None]*cn.Y
        A = E/3
        if t==3:
            A[1:] += A[0]*dd[:,:,None,None]
        T = np.zeros_like(A)
        T[0] = reader.drift(E[0])
        for i in range(1,len(T)):
            T[i] = T[0]@lr.right_derivative(A[0],A[i])
        U = product(U,T)
        out.append((opening,central(E),loops))
    return tuple(np.stack(q,axis=1) for q in zip(*out,strict=True))


def vector(values,mode):
    arrays = []
    for i,a in enumerate(values):
        if (mode=='electric' and i==2) or (mode=='loops' and i!=2):
            continue
        if mode in ['doublet','triplet']:
            if i!=2:
                continue
            a = a[:,:,2:] if mode=='doublet' else a[:,:,:2]
        if mode=='first':
            start = 2 if i==1 else 3
            a = a[start:start+1]
        if mode=='through24':
            a = a[:24]
        arrays.append(a.ravel())
    return np.concatenate(arrays)/np.sqrt(3)


def design(data,mode):
    src,y,field,ref,deriv = data
    X = np.column_stack([vector([d[i] for d in deriv],mode) for i in range(1,6)])
    return X,vector(y,mode)-vector(ref,mode)


def fit(panel,mode,individual=False):
    items = [design(data,mode) for data in panel]
    X = np.vstack([x for x,_ in items])
    y = np.concatenate([u for _,u in items])
    if individual:
        from scipy.linalg import block_diag
        X = np.column_stack([X[:,0],block_diag(*[x[:,1:] for x,_ in items])])
    scales = np.linalg.norm(X,axis=0)
    base = X/scales
    u,s,v = np.linalg.svd(base,full_matrices=False)
    if min(s)<1.e-10:
        raise ValueError('singular design')
    Q = v.T/scales[:,None]/s
    x = Q@(u.T@y)
    sd = np.linalg.norm(Q,axis=1)
    return dict(estimate=x.tolist(),se=sd.tolist(),alone=1/scales[0],
                signal=float(np.linalg.norm(u.T@y)),condition=float(max(s)/min(s)))


def check(panel,fit,mode='all',individual=False):
    x = np.array(fit['estimate'])
    totals = np.zeros(4)
    for k,data in enumerate(panel):
        src,y,field,ref,deriv = data
        coeff = np.r_[x[0],x[1+4*k:5+4*k]] if individual else x
        curve = vector(nonlinear(src,field,coeff,True),mode)-vector(ref,mode)
        X,residual = design(data,mode)
        approx = X@coeff
        error = curve-approx
        totals += [curve@curve,error@error,curve@(residual-.5*curve),
                   approx@(residual-.5*approx)]
    return dict(distance=np.sqrt(totals[0]),nonlinear=np.sqrt(totals[1]),
                nats=totals[2],linear_nats=totals[3])


def build(key):
    src,y,field,_ = trial.prepare(key)
    deriv = derivatives(src,field)
    ref = pr.predict(src,0.)
    err = max(np.max(abs(a[0]-b)) for a,b in zip(deriv,ref,strict=True))
    if err>1.e-5:
        raise ArithmeticError(err)
    return src,y,field,ref,deriv


def run():
    archive = {f'L{l}-{s}':build(f'L{l}-{s}') for l,s in BOOKINGS if l==2}
    out = {}
    main = list(archive.values())
    for m in ['all','electric','loops','through24','first','shorter','individual']:
        items = main[1:] if m=='shorter' else main
        mode = m if m not in ['shorter','individual'] else 'all'
        result = fit(items,mode,m=='individual')
        if m!='first':
            result['check'] = check(items,result,mode,m=='individual')
        if m in ['electric','loops']:
            result['held'] = check(items,result,'electric' if m=='loops' else 'loops')
        out[m] = result
        print(m,result['estimate'][:2],result['se'][:2],result.get('check'),flush=True)
    return out


if __name__=='__main__':
    (HERE/'local_rate_fit.json').write_text(json.dumps(run(),indent=2,allow_nan=False)+'\n')
