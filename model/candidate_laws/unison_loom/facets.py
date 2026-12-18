"""Predict angular splitting from the OPH polyhedral surface, no new bookings."""
import json

import numpy as np
from scipy.sparse import coo_matrix, diags, eye
from scipy.sparse.linalg import eigsh

from ..chime.sphere import sphere
from .relativity import HERE, BOOKINGS, ACTION, H, band, data, propagate, score, summary

MULTIPLETS = (3,5,3,4,5,4)


def sectors():
    a = 0
    for n in MULTIPLETS:
        yield slice(a,a+n)
        a += n


def spectrum(level):
    """Lumped triangular Laplacian on the edge-one icosahedron."""
    f = sphere(level)
    i,j = f.ravel(),np.roll(f,1,axis=1).ravel()
    adj = coo_matrix((np.ones(len(i)),(i,j))).tocsc()
    M = adj.sum(axis=1).A1/6
    w = diags(1/np.sqrt(M))
    op = 6*eye(len(M))-w@adj@w
    start = np.random.default_rng(17).normal(size=len(M))
    e,u = eigsh(op,29,sigma=-1.e-4,v0=start,ncv=96)
    order = np.argsort(e)
    e,u = e[order],u[:,order]
    error = float(np.max(np.linalg.norm(op@u-u*e,axis=0)))
    if error > 1.e-9 or e[25]-e[24]<1.e-6:
        raise ArithmeticError('unresolved angular sector')
    mu = e[1:25]*(2/3)*4**level
    for s in sectors():
        if np.ptp(mu[s])>1.e-7:
            raise ArithmeticError('missing symmetry partners')
        mu[s] = mu[s].mean()
    return mu,(w@u[:,1:25])[:162],error


def align(v,inst):
    M = abs(inst['C']).sum(0)/6
    w = np.sqrt(M)[:,None]
    out = []
    for s in sectors():
        q = np.linalg.qr(w*v[:len(M),s])[0]
        out.append(float(np.linalg.svd(q.T@(w*inst['V'][:,s]),compute_uv=False).min()))
    return out


def predict(mu,low):
    a,b = np.square(low)
    speed2 = (b-a)/(mu[3]-mu[0])
    mass2 = a-speed2*mu[0]
    omega = np.sqrt(speed2*mu+mass2)
    if min(speed2,mass2)<=0 or H*omega.max()>=np.pi:
        raise ValueError("no positive principal dispersion")
    k = 2/H*np.sin(H*omega/2)
    return k,dict(speed2=float(speed2),mass2=float(mass2),
                  k=[float(k[b.start]) for b in sectors()])


def trial(i,d,y,l,k):
    b = band(l)
    u = {name:val[...,b] for name,val in d.items()}
    truth = propagate(**u,k=i['k'][b])
    guess = propagate(**u,k=k[b])
    return score(truth,y[:,b],guess,k[b],i['alpha'][b],ACTION)


def run():
    omit = json.loads((HERE/'quantum_surface.json').read_bytes())['omit']
    book = {f'L{l}-{s}':data(f'L{l}-{s}') for l,s in BOOKINGS}
    result = {}
    for level in [4,5]:
        mu,v,error = spectrum(level)
        groups = {}
        for name in ['L1','L2','shorter']:
            rows = [z for key,z in book.items() if key.startswith(name)
                    or (name=='shorter' and key.startswith('L2') and key!=omit)]
            i = rows[0][0]
            k,model = predict(mu,i['model']['omega'][:2])
            block = dict(model,alignment=align(v,i))
            for code,l in [('third',3),('fourth',4)]:
                block[code] = summary(sum(trial(*r,l,k) for r in rows))
            groups[name] = block
        result[str(level)] = dict(mu=[float(mu[b.start]) for b in sectors()],
                                  max_residual=error,groups=groups)
    return result


if __name__=='__main__':
    report = run()
    (HERE/'facets.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(report['5']['groups'])
