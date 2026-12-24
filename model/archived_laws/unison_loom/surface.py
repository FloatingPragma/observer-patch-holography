"""Surface circulation forecasts from received reports only. See SURFACE.md."""
import json

import numpy as np
from scipy.linalg import eigh, solve_triangular
from scipy.stats import chi2

from ..unison.round_screen.geometry import chart
from ..unison_dwell.read import receive
from ..chime import sphere
from ..unison_weave.continuity import endpoints
from .balance import H, S, ALPHA
from .law import BOOKINGS, HERE
from .sweep import oriented


def harmonics(xyz):
    """Real l=1 and 2 with mean square one on the unit sphere."""
    x,y,z = xyz.T
    return np.column_stack([np.sqrt(3)*xyz,np.sqrt(15)*x*y,np.sqrt(15)*y*z,
                            np.sqrt(15)*z*x,np.sqrt(15)/2*(x*x-y*y),
                            np.sqrt(5)/2*(3*z*z-1)])


def frame(info):
    C,sgn = oriented(info)
    M = abs(C).sum(axis=0)/6
    eig,V = eigh(C.T@C,np.diag(M))
    if eig[1]<1e-6 or eig[9]-eig[8]<1e-6:
        raise ValueError('ambiguous bands')
    target = harmonics(chart(info['faces']).xyz)
    align = []
    omega = []
    for begin,end in [(1,4),(4,9)]:
        if np.ptp(eig[begin:end])>1e-11:
            raise ValueError('split multiplet')
        # Rotate two equivalent bases, using only the oriented mesh.
        section = V[:,begin:end]
        t = target[:,begin-1:end-1]
        weighted = np.sqrt(M[:,None])*t
        gram = section.T@(M[:,None]*t)
        u,d,vh = np.linalg.svd(gram)
        section = section@u@vh
        # Principal cosines compare the subspaces with sampled harmonics.
        q,_ = np.linalg.qr(weighted)
        align.append(np.linalg.svd(q.T@(np.sqrt(M[:,None])*section),
                                   compute_uv=False).tolist())
        V[:,begin:end] = section
        omega.extend([np.sqrt(eig[begin:end].mean())]*(end-begin))
    k = np.array(omega)
    V = V[:,1:9]
    P = (C@V)/k
    gram = V.T@V
    alpha = ALPHA*np.diag(gram)
    if (np.max(abs(gram-np.diag(np.diag(gram))))>1e-10
            or np.ptp(alpha[:3])>1e-10 or np.ptp(alpha[3:])>1e-10):
        raise ValueError("correlated loop readings")
    return dict(k=k,V=V,P=P,sgn=sgn,M=M,alignment=align,alpha=alpha,
                round=k[0]*np.sqrt(np.repeat([1.,3.],[3,5])))


def forcing(info, tape, basis):
    slots,side = endpoints(info)
    code = sphere._codes(info).reshape(len(slots),-1,3).transpose(1,0,2).astype(int)
    gain = code//3 % 3-code//27
    i,pos = np.where(side==1)
    flux = np.empty_like(tape['lo'])
    flux[:,slots[i,pos]] = gain[:,i,pos]
    if not np.array_equal(flux[:,slots]*side,gain):
        raise ValueError("unmatched transfers")
    z = (2*tape['rate'][:,:,1]-3*tape['rate'][:,:,3])/5
    z0 = np.sqrt(S)*(tape['lo'][0]-tape['hi'][0])/2
    return dict(x0=z0@basis['P'],j=flux@basis['P'],
                g=(z*basis['sgn'])@basis['V'])


def read(key):
    info,tape,_,receipts = receive(HERE/'records'/key)
    if receipts != json.loads((HERE/'manifest.json').read_bytes())[key]['receipts']:
        raise ValueError('wrong delivery')
    basis = frame(info)
    data = forcing(info,tape,basis)
    return dict(**basis,**data,y=tape['close']@basis['P'],
                o=((tape['lo']+tape['hi'])/2)@basis['P'])


def weak(x0, j, k):
    """Symplectic Euler map, zero initial electric signal, no loop input."""
    p = np.zeros_like(x0)
    x = x0.copy()
    trace = []
    for current in j:
        p = p+current-H*k*k*x
        x = x+H*p
        trace.append(p)
    return np.array(trace)


def prediction(d, k, current=1):
    return np.cumsum(current*d['j']-H*k*d['g'],axis=0)


def check(d, band, k, current=1):
    """Joint whitened residual. Condition on other projections to test a drive."""
    t,m = d['y'][:,band].shape
    gains = k[band]
    if np.ptp(gains)>1e-11:
        raise ValueError('need one multiplet')
    A = -H*gains[0]*np.tri(t)
    J = np.cumsum(d['j'][:,band],axis=0)
    y,z = d['y'][:,band],d['g'][:,band]
    R = y-current*J-A@z
    alpha = d['alpha'][band][0]
    cov = (np.eye(t)+alpha*A@A.T)/S
    L = np.linalg.cholesky(cov)
    def whiten(a):
        return solve_triangular(L,a,lower=True)
    residual = whiten(R)
    # W and R are independent under the tested law, even for unknown means.
    W = z+(alpha/S)*A.T@np.linalg.solve(cov,R)
    shift = whiten(-H*np.cumsum(W,axis=0)*d['k'][band])
    src = whiten(J)
    return np.array([m*t,np.sum(residual**2),np.sum(residual*shift),
                     np.sum(shift**2),np.sum(residual*src),np.sum(src**2)])


def summary(products):
    n,loss,b,a,e,c = products
    return dict(n=int(n),chi2=float(loss),tail=float(chi2.sf(loss,n)),
                loop_score=float(b/np.sqrt(a)),current_score=float(e/np.sqrt(c)),
                loop_se=float(1/np.sqrt(a)),current_se=float(1/np.sqrt(c)))

def panel(rows, band):
    out = {}
    for name,select,current in [
            ('native',lambda d:d['k'],1),
            ('round',lambda d:d['round'],1),
            ('flat_bands',lambda d:np.full(8,d['k'][0]),1),
            ('no_current',lambda d:d['k'],0),
            ('no_loop',lambda d:0*d['k'],1),
            ('reverse',lambda d:-d['k'],1)]:
        out[name] = summary(sum(check(d,band,select(d),current) for d in rows))
    for code in ('k','round'):
        losses = []
        for d in rows:
            residual = d['y']-weak(d['x0'],d['j'],d[code])
            losses.extend((S*residual[:,band]**2).ravel())
        loss = sum(losses)
        out['weak_'+code] = dict(n=len(losses),chi2=float(loss),
                                  tail=float(chi2.sf(loss,len(losses))))
    return out


def run():
    data = {f'L{l}-{s}':read(f'L{l}-{s}') for l,s in BOOKINGS}
    omit = max(data,key=lambda k:len(data[k]['y']))
    result = dict(omit=omit)
    for name,level in [('L1',1),('L2',2),('shorter',2)]:
        rows = [v for k,v in data.items() if k.startswith(f'L{level}-')
                and (name!='shorter' or k!=omit)]
        d = rows[0]
        result[name] = dict(k=d['k'].tolist(),round=d['round'].tolist(),
                            alignment=d['alignment'],alpha=d['alpha'].tolist(),radius=float(np.sqrt(2)/d['k'][0]),
                            dipole=panel(rows,slice(3)),quadrupole=panel(rows,slice(3,8)),
                            joint={})
        for key in result[name]['dipole']:
            a,b = (result[name][harm][key] for harm in ('dipole','quadrupole'))
            n,loss = a['n']+b['n'],a['chi2']+b['chi2']
            result[name]['joint'][key] = dict(n=n,chi2=loss,tail=float(chi2.sf(loss,n)))
    return result


if __name__=='__main__':
    report = run()
    (HERE/'surface.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    for key in ('L1','L2','shorter'):
        print(key,np.round(report[key]['k'],4),report[key]['alignment'])
        for code,stats in report[key]['joint'].items():
            j = report[key]['quadrupole'][code]
            print(code,stats['n'],round(stats['chi2'],1),round(stats['tail'],5),
                  round(j.get('loop_score',0),2),round(j.get('current_score',0),2))
