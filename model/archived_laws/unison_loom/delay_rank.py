"""Exact bounds for the measured timing matrices and timing-only inference of the slow band."""
from fractions import Fraction
import json
import math

import numpy as np

from .delay_chart import HERE, table, rms, geometry


def centred(y,rows=True):
    """Return integer matrix and its denominator. Remove column means, optionally row means."""
    if not np.all(y==np.rint(y)):
        raise ValueError('expected integer labels')
    n,m = y.shape
    a = y.astype(np.int64)
    c = n*a-a.sum(axis=0)
    if rows:
        return m*c-c.sum(axis=1,keepdims=True),m*n
    return c,n


def recover(y):
    """Neither graph, source labels nor angular positions enter this calculation."""
    c,_ = centred(y)
    cov = c.T@c
    adj = cov>0
    np.fill_diagonal(adj,False)
    sq = adj.astype(int)@adj.astype(int)
    opposite = ~adj & (sq==0)
    if (not np.all(adj.sum(axis=1)==5) or not np.all(opposite.sum(axis=1)==1)
            or not np.all(sq[~opposite&~np.eye(12,dtype=bool)]==2)):
        raise ValueError('unrecognized timing graph')
    u = np.eye(12,dtype=int)-opposite.astype(int)
    v = adj.astype(int)-((~adj)&(sq==2)).astype(int)
    if (not np.array_equal(u@u,2*u) or not np.array_equal(v@v,10*u)
            or not np.array_equal(u@v,2*v) or np.any(u.sum(axis=0)) or np.any(v.sum(axis=0))
            or not np.array_equal(adj@u,v)):
        raise ValueError('wrong band products')
    return u,v,cov


def frame(u,v):
    g = u+v/math.sqrt(5)
    i = int(np.flatnonzero(v[0]>0)[0])
    j = int(np.flatnonzero((v[0]>0)&(v[i]>0))[0])
    tri = [0,i,j]
    xyz = np.linalg.solve(np.linalg.cholesky(g[np.ix_(tri,tri)]),g[tri]).T
    if np.max(abs(g-xyz@xyz.T))>1.e-10:
        raise ValueError('non-Euclidean Gram matrix')
    return xyz


def negatives(a):
    """Inertia by exact congruences, with zero pivots refused."""
    work = [[Fraction(int(x)) for x in row] for row in a]
    result = 0
    for i,row in enumerate(work):
        if not row[i]:
            raise ArithmeticError('zero pivot')
        result += row[i]<0
        for j in range(i+1,len(row)):
            r = work[j][i]/row[i]
            for k in range(i+1,len(row)):
                work[j][k] -= r*row[k]
    return result


def floor(y,d,rows=True):
    """Bound the largest d squared singular values from above by integers."""
    c,den = centred(y,rows)
    m = c.T@c
    bounds = []
    for i,v in enumerate(np.linalg.eigvalsh(m)[::-1][:d]):
        u = int(np.floor(v))+1
        if negatives(u*np.eye(len(m),dtype=np.int64)-m)>i:
            raise ArithmeticError('failed eigenvalue bound')
        bounds.append(u)
    lower = Fraction(int(m.trace())-sum(bounds),den**2*y.size)
    return dict(upper=bounds,mean_square_lower=str(lower),rms_lower=math.sqrt(lower))


def upper(y,u,v):
    """Upper bounds rounded out using rational bounds on 1/sqrt(5)."""
    a = y.astype(np.int64)
    c = 12*a-a.sum(axis=1,keepdims=True)
    m = c.T@c
    den = 10**15
    root = math.isqrt(den*den//5)
    b = int((m*v).sum())
    numer = int(4*m.trace()-(m*u).sum())*den-b*(root+(b<0))
    val = Fraction(numer,4*12**2*y.size*den)
    return dict(mean_square_upper=str(val),rms_upper=math.sqrt(val),
                leave_one_upper=1.5*math.sqrt(val))


def fit(y,u,v):
    g = u+v/np.sqrt(5)
    h = np.ones((12,12))/12+g/4
    xyz = frame(u,v)
    position = -y@xyz/4
    time = y.mean(axis=1)
    prediction = y@(1.5*h-.5*np.eye(12))
    coarse = upper(y,u,v)
    if abs(coarse['leave_one_upper']-rms(prediction-y))>1.e-8:
        raise ArithmeticError('omitted-column error mismatch')
    return dict(chart=coarse,plane=floor(y,2),fixed_time=floor(y,3,False),
                opposite_band=upper(y,u,-v),common_time=rms(12/11*(time[:,None]-y)),
                within5=int((abs(prediction-y)<=5+1.e-10).sum()),n=y.size,
                radius_mean=float(np.linalg.norm(position,axis=1).mean()),
                radius_sd=float(np.linalg.norm(position,axis=1).std()))


def diagram(y):
    u,v,cov = recover(y)
    g = u+v/np.sqrt(5)
    truth = geometry()
    if not np.allclose(truth@truth.T,g):
        raise ValueError('different carrier')
    return dict(cov=cov.tolist(),opposite=(u<0).argmax(axis=1).tolist(),
                edges=np.argwhere(np.triu(v==1)).tolist(),
                normalized_margin=float(np.min(np.abs(cov)/np.sqrt(np.outer(cov.diagonal(),cov.diagonal())))))


def single_source(y,d):
    """Classify each held question by direction, without supplying its address."""
    v = -(y-y.mean(axis=1,keepdims=True))@d/4
    return ((v@d.T).argmax(axis=1)).tolist()


def run():
    files = json.loads((HERE/'delay_readings.json').read_bytes())
    loop = table(files,'loops')[0]
    u,v,_ = recover(loop[:24])
    if any(not np.array_equal(a,b) for a,b in zip((u,v),recover(loop[24:])[:2])):
        raise ValueError('inconsistent graphs')
    result = dict(first=diagram(loop[:24]),last=diagram(loop[24:]),basis=frame(u,v).tolist())
    for name in ['loops','electric']:
        for stat in ['observed','odds','template','noise']:
            y = table(files,name,stat)[0]
            item = {}
            if stat!='noise':
                for k,d in {'pool':y,'first':y[:24],'last':y[24:],
                            **{str(i):z for i,z in enumerate(np.split(y,4))}}.items():
                    item[k] = fit(d,u,v)
                ids = single_source(y,frame(u,v))
                item.update(nearest=ids,matched=int(np.sum(np.array(ids)==np.arange(len(y))%12)))
            try:
                item['recovered'] = diagram(y)
            except ValueError:
                item['recovered'] = None
            result[f'{name}_{stat}'] = item
    return result


if __name__=='__main__':
    data = run()
    (HERE/'delay_rank.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    for name in ('loops_observed','loops_odds','electric_observed','electric_odds','loops_template'):
        r = data[name]
        print(name,r['matched'],bool(r['recovered']))
        for k in ['pool','first','last','0','1','2','3'] if name=='loops_observed' else ['pool']:
            x = r[k]
            print(k, np.round([x['chart']['rms_upper'],x['plane']['rms_lower'],
                x['fixed_time']['rms_lower'],x['chart']['leave_one_upper'],
                x['opposite_band']['rms_upper'],x['common_time'],x['radius_mean'],x['radius_sd']],3),
                x['within5'],x['n'])
