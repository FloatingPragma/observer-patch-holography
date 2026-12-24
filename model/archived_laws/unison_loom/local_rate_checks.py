"""Noisy contrasts that a first-order change of weights cannot absorb."""
import json
import numpy as np
from scipy.stats import chi2

from . import local_rate as lr, local_rate_trial as trial
from .local_rate import HERE,BOOKINGS


def reading(K,res):
    U,s,V = np.linalg.svd(K,full_matrices=True)
    n = len(s)
    if not s[-1]>1.e-12:
        raise ArithmeticError('ill-conditioned derivative')
    left = U[:,n:]
    if np.linalg.norm(left.T@K)>1.e-10:
        raise ArithmeticError('contaminated contrast')
    ntest = left.shape[1]
    test = float(np.linalg.norm(left.T@res)**2/3)
    error = np.linalg.norm(V.T/s,axis=1)*np.sqrt(3)
    return dict(columns=n,minimum=float(s[-1]),maximum=float(s[0]),
                se=np.quantile(error,[0.,.5,1.]).tolist(),df=ntest,chi2=test)


def check(key,t):
    src,data = lr.pr.record(key,t+1)
    m,U,E,gain = lr.experiment(key,t)
    J,K = lr.jacobian(m,U,E,gain)
    ref = lr.pr.predict(src,0.)[2][t]
    res = (data[2][t]-ref).ravel()
    _,P = trial.mapping(src.info)
    F = m.corners
    A,B = K[:,:F],K[:,F:]@P
    clock = np.column_stack([A+B,A-B])
    q = K.reshape(F,4,-1)
    def rank(x):
        return int(np.linalg.matrix_rank(x,tol=1.e-10))
    return dict(weights=reading(K,res),clock=reading(clock,res),
                extra=reading(np.vstack([J,K]),np.r_[data[1][t-1]-lr.cn.central(
                    E+gain[:,None,None]*lr.cn.Y-lr.reader.loops_and_gradient(m,U)[1]/3),res]),
                triplet=rank(q[:,:2].reshape(2*F,-1)),
                doublet=rank(q[:,2:].reshape(2*F,-1)),electric=rank(J))


def run():
    entries = {f'L{l}-{s}':[check(f'L{l}-{s}',t) for t in range(1,4)] for l,s in BOOKINGS}
    result = dict(histories=entries)
    for level in ['L1','L2','both']:
        allrows = [v for k,series in entries.items() if k.startswith(level) or level=='both'
                   for v in series]
        result[level] = {}
        for group in ['weights','clock','extra']:
            rows = [row[group] for row in allrows]
            dfs = sum(x['df'] for x in rows)
            ss = sum(x['chi2'] for x in rows)
            se = np.array([x['se'] for x in rows])
            result[level][group] = dict(df=dfs,chi2=ss,upper=float(chi2.sf(ss,dfs)),
                                        best=float(se[:,0].min()),median=se[:,1].tolist())
    print(result['both'])
    return result


if __name__=='__main__':
    (HERE/'local_rate_checks.json').write_text(json.dumps(run(),indent=2,allow_nan=False)+'\n')
