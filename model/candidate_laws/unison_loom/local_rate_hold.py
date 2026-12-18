"""Out-of-history checks and a nuisance-projected clock comparison."""
import json
import numpy as np

from . import local_rate_fit as fit
from .local_rate import HERE,BOOKINGS
from . import reader


def projected(X,y):
    v = X[:,0]
    rest = X[:,1:]
    Q = np.linalg.qr(rest,mode='reduced')[0]
    z = v-Q@(Q.T@v)
    norm = np.linalg.norm(z)
    w = z/norm
    return dict(estimate=float(w@y/norm),se=float(1/norm),standard=float(w@y),
                largest_squared=float(np.max(w*w)),effective=float(1/np.sum(w**4)),
                residual=float(np.max(abs(w@(rest/np.linalg.norm(rest,axis=0))))))


def no_clock(group):
    panels = [fit.design(data,'all') for data in group]
    X = np.vstack([X[:,1:] for X,_ in panels])
    y = np.concatenate([y for _,y in panels])
    v = np.linalg.norm(X,axis=0)
    return dict(estimate=[0.]+(np.linalg.lstsq(X/v,y,rcond=None)[0]/v).tolist())


def moments(data):
    X,y = fit.design(data,'all')
    m = reader.layout(data[0].info)
    count = len(data[0].gain)
    L = len(m.pair)
    A = np.arange(len(y))
    ios = A[:2*count*L].reshape(2,count,L)
    loops = A[2*count*L:].reshape(count,m.corners,4)
    out = dict(all=projected(X,y))
    for i in [0,m.n-1]:
        e = (m.pair==i).any(1)
        f = data[0].info['faces'][i]
        k = np.r_[ios[:,:,e].ravel(),loops[:,f].ravel()]
        out[str(i)] = projected(X[k],y[k])
    return out


def run():
    archive = {f'L{l}-{s}':fit.build(f'L{l}-{s}') for l,s in BOOKINGS if l==2}
    results = {}
    for key,one in archive.items():
        group = [v for k,v in archive.items() if k!=key]
        guess = fit.fit(group,'all')
        null = no_clock(group)
        predict = fit.check([one],guess)
        fixed = fit.check([one],null)
        info = moments(one)
        obs = info['all']
        # Independent period slope on training, individual calibrations.
        independent = fit.fit(group,'all',True)
        x = independent['estimate'][0]/obs['se']
        ans = dict(training=guess,no_clock=null,held=predict,held_null=fixed,
                   difference=predict['nats']-fixed['nats'],measured=info,
                   individual=independent['estimate'][0],projected=x*obs['standard']-.5*x*x)
        results[key] = ans
        print(key,guess['estimate'][0],predict,ans['difference'],ans['projected'],flush=True)
    return results


if __name__=='__main__':
    (HERE/'local_rate_hold.json').write_text(json.dumps(run(),indent=2,allow_nan=False)+'\n')
