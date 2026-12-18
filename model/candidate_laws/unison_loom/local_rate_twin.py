"""Hold out one complex block. Follow a short family of identical doublet means."""
import json
import numpy as np
from scipy.linalg import lu_factor,lu_solve

from . import local_rate as lr, local_rate_fit as fit, local_rate_trial as trial
from .local_rate import HERE,BOOKINGS


def twin(key,t=3):
    m,U,E,gain = lr.experiment(key,t)
    src,data = lr.pr.record(key,t+1)
    _,P = trial.mapping(src.info)
    F = m.corners
    seam = int(np.flatnonzero((m.pair==0).any(1))[0])
    J,K = lr.jacobian(m,U,E,gain)
    def restrict(q):
        return np.column_stack([q[:,:F],q[:,F:]@P])
    A = restrict(K).reshape(F,4,2*F)[:,2:].reshape(2*F,2*F)
    A[0] = restrict(J)[seam]
    lu = lu_factor(A)
    def read(x):
        V,Q,_ = lr.rates(m,U,E,gain,1+x[:F],P@(1+x[F:]))
        electric = lr.cn.central(Q)
        signals = lr.reader.loops_and_gradient(m,V)[0]
        a = signals[:,2:].ravel().copy()
        a[0] = electric[seam]
        return a,electric,signals
    x = np.zeros(2*F)
    ref,e0,r0 = read(x)
    unit = np.zeros_like(x)
    unit[0] = 1.
    dx = lu_solve(lu,unit)
    slope = (dx[0]+dx[F])/2
    target = .001/np.max(abs(dx))
    for steps in range(20):
        x = target*dx
        for k in range(15):
            a,e,r = read(x)
            err = a-ref-target*unit
            if np.max(abs(err))<1.e-13:
                break
            x -= lu_solve(lu,err)
            if np.max(abs(x))>.02:
                break
        if np.max(abs(err))<1.e-13 and np.max(abs(r[:,2:]-r0[:,2:]))<1.e-10:
            break
        target *= .5
    else:
        raise ArithmeticError('reduce continuation step')
    # Recompute the witness with a different gradient and matrix exponential.
    mesh = lr.cn.Mesh(src.info)
    V,Q,_ = trial.separate(mesh,U,E,gain,1+x[:F],P@(1+x[F:]))
    check = lr.cn.channels(mesh.loops(V))
    if np.max(abs(check-r))>1.e-11:
        raise ArithmeticError('second solver')
    h = np.sqrt((1+x[:F])*(1+x[F:]))
    forecast = np.concatenate([e-e0,(r[:,:2]-r0[:,:2]).ravel()])
    residual = np.concatenate([data[1][t-1]-e0,(data[2][t,:,:2]-r0[:,:2]).ravel()])
    return dict(write=t,seam=seam,steps=steps,increment=target,slope=slope,
                corner0=float(h[0]-1),largest_period=float(np.max(abs(h-1))),
                doublet=float(np.max(abs(check[:,2:]-r0[:,2:]))),
                triplet=float(np.max(abs(check[:,:2]-r0[:,:2]))),
                distance=float(np.linalg.norm(forecast)/np.sqrt(3)),
                nats=float(forecast@(residual-forecast/2)/3))


def run():
    cases = {f'L{l}-{s}':twin(f'L{l}-{s}') for l,s in BOOKINGS}
    items = [fit.build(f'L{l}-{s}') for l,s in BOOKINGS if l==2]
    out = {'twin':cases}
    for a,b in [('triplet','doublet'),('doublet','triplet')]:
        result = fit.fit(items,a)
        result['held'] = fit.check(items,result,b)
        result['training'] = fit.check(items,result,a)
        out[a] = result
        print(a,result['estimate'][0],result['se'][0],result['held'],flush=True)
    return out


if __name__=='__main__':
    (HERE/'local_rate_twin.json').write_text(json.dumps(run(),indent=2,allow_nan=False)+'\n')
