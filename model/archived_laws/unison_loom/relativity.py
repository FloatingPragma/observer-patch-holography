"""Conditional Klein–Gordon predictions on the delivered Loom journals."""
import json

import numpy as np
from scipy.linalg import eigh, solve_triangular
from scipy.special import eval_legendre
from scipy.stats import chi2, norm

from ..chime import ports, sphere
from ..unison.round_screen.geometry import chart
from ..unison_dwell.read import receive
from .balance import ALPHA
from .law import HERE, BOOKINGS
from .quantum_surface import response
from .reader import H, S, Y, drift, layout, loops_and_gradient, pulses
from .score import WINDOW
from .sweep import oriented

ACTION = .000109


def band(l):
    return slice(l*l-1, (l+1)**2-1)


def dispersion(k):
    """Two mesh frequencies, no outcomes or higher eigenvalues."""
    a,b = 2*np.arcsin(H*np.asarray(k)/2)/H
    speed2 = (b*b-a*a)/4
    mass2 = a*a-2*speed2
    if min(speed2,mass2) <= 0:
        raise ValueError('no positive mass and speed on this branch')
    l = np.arange(1,5)
    z = l*(l+1)
    omega = np.sqrt(mass2+speed2*z)
    if H*omega[-1] >= np.pi:
        raise ValueError('outside principal sampling band')
    def sample(w):
        return (2*np.sin(H*w/2)/H).tolist()
    return dict(speed2=float(speed2),mass2=float(mass2),omega=omega.tolist(),
                kg=sample(omega), massless=sample(a*np.sqrt(z/2)),
                constant=sample(np.repeat(a,4)),
                quadratic=sample(a+(b-a)*(z-2)/4))


def instrument(info):
    C,sgn = oriented(info)
    M = abs(C).sum(axis=0)/6
    L,V = eigh(C.T@C,np.diag(M))
    if min(L[(l+1)**2]-L[(l+1)**2-1] for l in range(5)) < 1.e-8:
        raise ValueError('ambiguous angular cut')
    V = V[:,1:25]
    k = np.sqrt(L[1:25])
    P = (C@V)/k
    alpha = ALPHA*(V.T@V)
    xyz = chart(info['faces']).xyz
    alignment = []
    for l in range(1,5):
        b = band(l)
        # Addition theorem. The range samples the complete multiplet.
        w = np.sqrt(M)[:,None]
        kernel = w*eval_legendre(l,xyz@xyz.T)*w.T
        e,q = eigh(kernel)
        if e[-(2*l+1)] < 1e-6 or e[-(2*l+2)] > 1e-8:
            raise ValueError('unresolved chart')
        gram = q[:,-(2*l+1):].T@(w*V[:,b])
        alignment.append(float(np.linalg.svd(gram,compute_uv=False).min()))
        if np.max(abs(alpha[b,b]-np.diag(alpha[b,b].diagonal())))>1.e-10:
            raise ValueError('non-diagonal noise within a band')
    if np.max(abs(alpha[:15,:15]-np.diag(alpha[:15,:15].diagonal()))) > 1.e-10:
        raise ValueError('lower bands share loop noise')
    return dict(V=V,k=k,C=C,sgn=sgn,P=P,alpha=alpha.diagonal(),
                alignment=alignment,model=dispersion([k[:3].mean(),k[3:8].mean()]))


def current(info,mesh):
    words = sphere._codes(info).reshape(mesh.n,-1,3).astype(int)
    code = words[mesh.pair[:,0],:WINDOW,mesh.slot[:,0]].T
    return code//3%3-code//27


def source(mesh,z,flux,inst):
    """Replay only from the opening difference and ordered contacts."""
    U = pulses(ports.H[mesh.port],z)
    E = np.zeros_like(U)
    phase = z.copy()
    M = []
    for f in flux:
        loop,grad = loops_and_gradient(mesh,U)
        force = (2*loop[:,1]-3*loop[:,3])*inst['sgn']/5
        M.append((force-phase@inst['C'])@inst['V'])
        E += f[:,None,None]*Y-H*grad
        phase += H*E[:,:3,:3].trace(axis1=1,axis2=2).imag
        U = U@drift(E)
    return dict(x0=z@inst['P'],j=flux@inst['P'],m=np.array(M))


def propagate(x0,j,m,k):
    """Exact continuum rotation in canonical coordinates, one kick per write."""
    theta = 2*np.arcsin(H*k/2)
    omega = theta/H
    co,si = np.cos(theta),np.sin(theta)
    A = np.sqrt(theta/si)
    shear = H*k*k/2
    q,pi = x0/A,-A*shear*x0
    out = []
    for u,d in zip(j,m,strict=True):
        x = A*q
        p = pi/A+shear*x
        pi += A*(u-H*k*d)
        q,pi = co*q+si*pi/omega,co*pi-omega*si*q
        out.extend((p,k*x+d,pi/A+shear*A*q))
    return np.stack(out)


def data(key):
    info,tape,_,receipts = receive(HERE/'records'/key)
    if receipts != json.loads((HERE/'manifest.json').read_bytes())[key]['receipts']:
        raise ValueError('wrong delivery')
    inst = instrument(info)
    mesh = layout(info)
    z = np.sqrt(S)*(tape['lo'][0]-tape['hi'][0])/2
    design = source(mesh,z,current(info,mesh),inst)
    loop = (2*tape['rate'][:WINDOW,:,1]-3*tape['rate'][:WINDOW,:,3])/5
    y = np.stack([((tape['lo'][:WINDOW]+tape['hi'][:WINDOW])/2)@inst['P'],
                  (loop*inst['sgn'])@inst['V'],tape['close'][:WINDOW]@inst['P']],
                 axis=1).reshape(-1,24)
    return inst,design,y


def score(truth,y,guess,k,alpha,action):
    t = len(y)//3
    scale = np.sqrt(S)*np.tile(np.stack([np.ones_like(alpha),1/np.sqrt(alpha),
                                        np.ones_like(alpha)]),(t,1))
    loss = penalty = projection = distance2 = 0.
    for i,gain in enumerate(k):
        a,b = response(t,gain,alpha[i])
        cov = np.eye(3*t)+action*(a@a.T)+action**2*(b@b.T)
        L = np.linalg.cholesky(cov)
        test = np.column_stack([y[:,i]-guess[:,i],truth[:,i]-guess[:,i]])
        r,q = solve_triangular(L,scale[:,i,None]*test,lower=True).T
        loss += r@r
        projection += r@q
        distance2 += q@q
        penalty += np.log(np.diag(L)).sum()
    base = np.sum(((y-truth)*scale)**2)
    return np.array([y.size,loss,base,penalty,projection,distance2])


def trial(inst,d,y,l):
    b = band(l)
    k = inst['k'][b]
    u = {name:val[...,b] for name,val in d.items()}
    truth = propagate(**u,k=k)
    scores = {}
    for name in ['native','kg','zero_action','no_m','massless','constant','quadratic']:
        ref = 'kg' if name in ['zero_action','no_m'] else name
        gain = k if name=='native' else np.full_like(k,inst['model'][ref][l-1])
        guess = propagate(u['x0'],u['j'],u['m']*(name!='no_m'),gain)
        action = 0. if name=='zero_action' else ACTION
        scores[name] = score(truth,y[:,b],guess,gain,inst['alpha'][b],action)
    return scores


def summary(row):
    n,loss,base,penalty,projection,d2 = row
    z = float(projection/np.sqrt(d2)) if d2>1.e-16 else None
    return dict(n=int(n),chi2=loss,upper=float(chi2.sf(loss,n)),
                gain_vs_classical_mesh=(base-loss)/2-penalty,
                separation=float(np.sqrt(d2)),toward_mesh=z,
                two_sided=None if z is None else float(2*norm.sf(abs(z))))


def run():
    omit = json.loads((HERE/'quantum_surface.json').read_bytes())['omit']
    report = dict(action=ACTION,window=WINDOW,omit=omit,layouts={},trials={},groups={})
    book = {}
    for l,s in BOOKINGS:
        key = f'L{l}-{s}'
        i,d,y = data(key)
        report['layouts'][key[:2]] = dict(**i['model'],alignment=i['alignment'],
                                           mesh=i['k'].tolist())
        book[key] = {n:trial(i,d,y,n) for n in range(1,5)}
        report['trials'][key] = {str(n):summary(row['kg']) for n,row in book[key].items()}
    for group in ['L1','L2','shorter','all_low']:
        keys = [key for key in book if (group=='all_low' or key.startswith(group)
                or (group=='shorter' and key.startswith('L2') and key!=omit))]
        block = {}
        for code,degrees in [('low',[1,2]),('third',[3]),('fourth',[4])]:
            if group=='all_low' and code!='low':
                continue
            rows = [book[key][n] for key in keys for n in degrees]
            block[code] = {name:summary(sum(r[name] for r in rows)) for name in rows[0]}
        report['groups'][group] = block
    return report


if __name__=='__main__':
    report = run()
    (HERE/'relativity.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    for group,block in report['groups'].items():
        for code,scores in block.items():
            print(group,code,scores['kg'])
