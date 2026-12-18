"""Map the same delivered angular histories to light-cone cuts at several depths."""
import json

import numpy as np
from scipy.linalg import cholesky
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path
from scipy.special import eval_legendre
from scipy.stats import chi2

from ..unison_dwell.read import receive
from . import surface
from .law import HERE, BOOKINGS
from .reader import H, S


def modes(phase):
    return {'modular':2*np.pi*phase/np.log(3.), 'slow':phase/(2*np.pi), 'flat':0.}


def ray(u,n,gamma):
    """Cosine to the direction of a cut at the two given sky endpoints."""
    if gamma==0:
        return 1-2*u/n,1/n
    return 1-2*np.expm1(-gamma*u)/np.expm1(-gamma*n),gamma/(2*np.tanh(gamma*n/2))


def weights(n,gamma,l,k,order=20):
    """Funk–Hecke coefficients for the continuous kicked Klein–Gordon readout."""
    theta = 2*np.arcsin(H*k/2)
    u,w = np.polynomial.legendre.leggauss(order)
    r = (1+u)/2
    z,a = ray(np.arange(n)[:,None]+r,n,gamma)
    kernel = a*eval_legendre(l,z)*w/2
    left = kernel@np.sin(theta*(1-r))/np.sin(theta)
    right = kernel@np.sin(theta*r)/np.sin(theta)
    return left+right,H*k*k*left


def probe(t,n,gamma,l,k):
    """Return the matrix acting on closing P and the coefficient of X_initial."""
    a,b = weights(n,gamma,l,k)
    rows = np.arange(t-n+1)[:,None]
    A = np.zeros((len(rows),t))
    B = np.zeros_like(A)
    A[rows,rows+np.arange(n)] = a
    B[rows,rows+np.arange(n)] = b
    return A+H*B@np.tri(t,k=-1),B.sum(axis=1)


def packet(key):
    info,tape,_,receipts = receive(HERE/'records'/key)
    if receipts != json.loads((HERE/'manifest.json').read_bytes())[key]['receipts']:
        raise ValueError('wrong delivery')
    basis = surface.frame(info)
    inputs = {k:tape[k] for k in ['lo','hi','rate']}
    d = surface.forcing(info,inputs,basis)
    d.update(k=basis['k'],alpha=basis['alpha'])
    n = len(info['faces'])
    adj = csr_matrix((np.ones(3*n),(np.repeat(np.arange(n),3),
                                     np.ravel(info['neighbors']))),shape=(n,n))
    radius = shortest_path(adj,indices=[0,n-1],unweighted=True).max(axis=1).astype(int)
    delivery = []
    for r,b in zip(receipts,radius,strict=True):
        if r['last_receipt']!=info['passes']+b or r['seal']!=r['last_receipt']+1:
            raise ValueError('missing prefix')
        delivery.append(dict(receiver=r['receiver'],lag=int(b),seal=r['seal']))
    return d,tape['close']@basis['P'],delivery


def forecast(d,l,n,gamma,force=1,current=1):
    b = slice(0,3) if l==1 else slice(3,8)
    k = d['k'][b][0]
    alpha = d['alpha'][b][0]
    t = len(d['j'])
    R,bias = probe(t,n,gamma,l,k)
    L = np.tri(t)
    B = -H*k*force*L
    p = current*L@d['j'][:,b]+B@d['g'][:,b]
    shift = np.outer(bias,d['x0'][b])
    V = (np.eye(t)+alpha*(B@B.T))/S
    return R@p+shift,R,shift,V,p


def compare(closing,d,l,n,gamma,force=1,current=1):
    b = slice(0,3) if l==1 else slice(3,8)
    predicted,R,shift,V,p = forecast(d,l,n,gamma,force,current)
    measured = R@closing[:,b]+shift
    # Project in whitened input coordinates to retain shared errors.
    root = cholesky(V,lower=True)
    _,s,vt = np.linalg.svd(R@root,full_matrices=False)
    rank = int(np.sum(s>1.e-11*s[0]))
    whitened = np.linalg.solve(root,closing[:,b]-p)
    score = np.sum((vt[:rank]@whitened)**2)
    std = np.linalg.norm(R@root,axis=1)
    return measured,predicted,std,np.array([rank*p.shape[1],score])


def summary(values):
    dof,score = np.sum(values,axis=0)
    return dict(dof=int(dof),chi2=float(score),upper=float(chi2.sf(score,dof)))


def run():
    timing = json.loads((HERE/'clock_fit.json').read_bytes())
    gammas = modes(timing['calibration']['theta'])
    totals = {}
    report = dict(gammas=gammas,omit=timing['omit'],examples={},scores={})
    controls = {'balance':(1,1),'omit_current':(1,0),'omit_force':(0,1),'reverse':(-1,1)}
    for level,seed in BOOKINGS:
        key = f'L{level}-{seed}'
        d,c,delivery = packet(key)
        sample = report['examples'][key] = dict(delivery=delivery,writes=len(c),cuts={})
        for code,g in gammas.items():
            for n in (1,2,4):
                tag = f'{code}_{n}'
                sample['cuts'][tag] = dict(rho=float(np.tanh(n*g/2)) if g else None,
                                           flat_radius_writes=n/2 if not g else None)
                for variant,(a,b) in controls.items():
                    if code!='modular' and variant!='balance':
                        continue
                    stats = totals.setdefault(tag,{}).setdefault(variant,{})
                    for l in (1,2):
                        measured,predicted,std,row = compare(c,d,l,n,g,a,b)
                        stats.setdefault(key,[]).append(row)
                        if variant=='balance':
                            sample['cuts'][tag][str(l)] = dict(
                                first=measured[0].tolist(),forecast=predicted[0].tolist(),
                                joint_error_first=float(std[0]),rows=len(measured),
                                retained=int(row[0]//(2*l+1)))
    for group in ['L1','L2','shorter']:
        block = report['scores'][group] = {}
        for tag,variants in totals.items():
            block[tag] = {}
            for label,rows in variants.items():
                block[tag][label] = summary([r for key,parts in rows.items()
                    if key.startswith(group) or (group=='shorter' and key[:2]=='L2'
                                                 and key!=timing['omit']) for r in parts])
    return report


if __name__=='__main__':
    report = run()
    (HERE/'sky.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    for k,v in report['scores']['L2'].items():
        print(k,v)
