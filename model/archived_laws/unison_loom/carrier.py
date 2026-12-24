"""Compare three candidate meanings of three directions. See CARRIER.md."""
import json

import numpy as np
from scipy.linalg import eigh, qr
from scipy.special import ndtr
from scipy.stats import chi2

from ..chime import ports, sphere
from ..unison_dwell.read import receive
from . import ruler
from .law import BOOKINGS, HERE
from .reader import layout, S
from .slow_band import gram, shells
from .sweep import oriented


def spatial(C):
    """Use the first nonconstant spectral cluster. No coordinates or port frame."""
    K = C.T@C
    roots,D,n = shells(K)
    mass = np.diag(K)/6
    eig,V = eigh(K,np.diag(mass))
    pick = (eig>1.e-10)&(eig<7/(n*n))
    k = np.sqrt(eig[pick])
    V = V[:,pick]
    # Give every history the same frame, even for arbitrary eigensolver bases.
    anchors = V[roots[[0,1,5]]]
    V = V@np.linalg.solve(anchors,np.linalg.cholesky(anchors@anchors.T))
    return V,(C@V)/k,roots,D


def panels(info):
    """Read outgoing placements separately at the owner and at the peer."""
    peers = info['partners']
    own = sphere._codes(info).reshape(len(peers),-1,3)
    peer = np.array([p[-1] for p in peers])
    slot = np.array([peers[j].index(i) for i,j in enumerate(peer)])
    home = own[:,:,2]//3%3
    mirror = own[peer,:,slot]%3
    if not np.array_equal(home,mirror):
        raise ValueError('placements disagree')
    if len(set(zip(peer,slot,strict=True)))!=len(home):
        raise ValueError('ambiguous mirror')
    total = home.sum(axis=0)
    if np.any(total!=sum(info['initial_loads'])) or np.any(total==0):
        raise ValueError('invalid transport')
    order = np.lexsort((slot,peer))
    p = home.T/total[:,None]
    q = mirror[order].T/total[:,None]
    if not np.array_equal(p[:,order],q):
        raise ValueError('calibration error')
    return p,q,order


def survey(features,p,q,order):
    """Use all response differences over the same active writes."""
    x = (features-features[0])/np.sqrt(features.shape[1])
    z = x@x.T
    d2 = np.diag(z)[:,None]+np.diag(z)[None,:]-2*z
    G = (d2[:1]+d2[:,:1]-d2)/2
    anchors = qr(G,pivoting=True,mode='economic')[2][:3]
    block = G[np.ix_(anchors,anchors)]
    L = np.linalg.cholesky(block)
    X = np.linalg.solve(L,G[anchors]).T
    path = p@X
    other = q@X[order]
    ev = np.linalg.eigvalsh(G)[::-1]
    return dict(anchors=anchors.tolist(),pivots=np.diag(L).tolist(),
                eigenvalues=ev[:4].tolist(),rank=int(np.linalg.matrix_rank(x)),
                nonplanar_fraction=float(ev[2]/ev[:3].sum()),
                minimum_squared_separation=float(np.min(d2[np.triu_indices(len(x),1)])),
                held_error=float(np.abs(X@X.T-G).max()),
                mean_error=float(np.abs(path-other).max()),
                motion_rank=int(np.linalg.matrix_rank(np.diff(path,axis=0))),
                total_path=float(np.linalg.norm(np.diff(path,axis=0),axis=1).sum()),
                first=path[0].tolist(),last=path[-1].tolist())


def leakage(info,H):
    """Expected full active pass, at fixed initial loads and appointment order."""
    mesh = layout(info)
    Q = np.linalg.qr(H-H.mean(axis=0))[0]
    end = Q.copy()
    for group in mesh.visits:
        a,b = mesh.pair[group].T
        end[a] = end[b] = (end[a]+end[b])/2
    block = Q.T@end
    return dict(leak=float(np.linalg.norm(end-Q@block)/np.linalg.norm(end)),
                response=np.linalg.svd(block,compute_uv=False).tolist())


def detector(info,tape):
    """Compare N and M using identical port indices, angles and gain."""
    d = ruler.settings(info,tape['lo'][0],tape['hi'][0])
    raw = tape['rate'][0,d['faces'],2:]
    measured = raw[:,0]+1j*raw[:,1]
    y = (np.exp(.5j*d['phase'])*measured).real
    def signal(axes):
        t = d['z'][...,None]/2
        q = np.concatenate([np.cos(t),np.sin(t)*axes[d['labels']]],axis=-1)
        prod = q[:,0]
        for j in range(1,6):
            prod = ruler.product(q[:,j],prod)
        return 2*prod[:,0]
    mu = signal(ports.M)
    np.testing.assert_allclose(mu,2*np.sum(d['x']*d['n'],axis=1),atol=1.e-12)
    def gain(other):
        observed,expected = ruler.contrast(y,mu,other)
        a = ndtr(np.sign(y)*mu*np.sqrt(S))
        b = ndtr(np.sign(y)*other*np.sqrt(S))
        return np.array([observed,expected,float(np.log(a/b).sum())])
    return {k:gain(signal(axes)) for k,axes in [('slow',ports.N),('slow_reflected',-ports.N),
                                                ('fast_reflected',-ports.M)]}


def trial(key):
    info,tape,_,receipts = receive(HERE/'records'/key)
    if receipts != json.loads((HERE/'manifest.json').read_bytes())[key]['receipts']:
        raise ValueError('wrong delivery')
    C,_ = oriented(info)
    V,P,roots,D = spatial(C)
    root = V[roots]
    norm = root@root.T
    norm /= np.trace(norm)/12
    faces = np.asarray(info['faces'])
    F = V[faces].mean(axis=1)
    y = tape['close']@P
    o = ((tape['lo']+tape['hi'])/2)@P
    data = survey(F@y.T,*panels(info))
    raw = (tape['close']@C)[:,faces].mean(axis=2)
    noise = (o[1:]-y[:-1])/np.sqrt(2)
    common = (o[1:]+y[:-1])/np.sqrt(2)
    return dict(writes=len(y),root_error=float(np.max(abs(norm-gram(D)))),
                fast_error=float(np.max(abs(norm-gram(D,True)))),
                survey=data,pass_mean=leakage(info,F),
                raw_rank=int(np.linalg.matrix_rank(raw-raw[:,:1])),
                difference_rank=int(np.linalg.matrix_rank((F-F[0])@noise.T)),
                common_gram=(S*common.T@common).tolist(),
                difference_gram=(S*noise.T@noise).tolist(),
                common_chi2=float(S*np.sum(common**2)),
                difference_chi2=float(S*np.sum(noise**2)),count=noise.size,
                detector={k:v.tolist() for k,v in detector(info,tape).items()})


def run():
    book = {f'L{l}-{s}':trial(f'L{l}-{s}') for l,s in BOOKINGS}
    omit = max(book,key=lambda k:book[k]['writes'])
    result = dict(runs=book,omit=omit)
    for group,level in [('L1','L1'),('L2','L2'),('shorter','L2')]:
        subset = [d for k,d in book.items() if k.startswith(level)
                  and (group!='shorter' or k!=omit)]
        panel = dict(detector={k:np.sum([d['detector'][k] for d in subset],axis=0).tolist()
                               for k in subset[0]['detector']})
        panel['n'] = n = sum(d['count'] for d in subset)
        for channel in ('common','difference'):
            value = sum(d[channel+'_chi2'] for d in subset)
            matrices = [np.asarray(d[channel+'_gram']) for d in subset]
            ev = np.linalg.eigvalsh(sum(matrices))
            separate = sum(np.linalg.eigvalsh(X)[0] for X in matrices)
            panel[channel] = dict(chi2=value,upper_tail=float(chi2.sf(value,n)),
                                  eigenvalues=ev.tolist(),plane_bound=float(chi2.sf(ev[0],n//3)),
                                  separate_min=float(separate),
                                  separate_bound=float(chi2.sf(separate,n//3)))
        result[group] = panel
    return result


if __name__=='__main__':
    out = run()
    (HERE/'carrier.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    for k,d in out['runs'].items():
        r = d['survey']
        print(k,d['root_error'],r['nonplanar_fraction'],r['motion_rank'],r['held_error'],
              d['raw_rank'],d['pass_mean']['leak'])
    for k in ('L1','L2','shorter'):
        print(k,out[k])
