"""Integer checks of detector order. All geometric feasibility checks are exact."""
from itertools import combinations, product
import json

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix

from .delay_chart import HERE, table, WINDOW
from .delay_rank import recover


def splits(y,k,*,resolved=False,uniform=False):
    """One of each complementary pair of sign words is sufficient."""
    pairs = np.array(list(combinations(range(len(y)),2)))
    i,j = pairs.T
    diff = y[i]-y[j]
    if resolved:
        diff[(y[i]>WINDOW)|(y[j]>WINDOW)] = 0
    limit = 1<<(k-1)
    best = dict(gap=0)
    count = 0
    for ids in combinations(range(12),k):
        d = diff[:,ids]
        code = (d>0)@(1<<np.arange(k))
        masks = np.minimum(code,2*limit-1-code)
        score = np.min(abs(d),axis=1)
        margin = np.zeros(limit,int)
        np.maximum.at(margin,masks,score.astype(int))
        skip = 0 if uniform else 1
        gap = int(margin[skip:].min())
        count += int(gap>0)
        if gap>best['gap']:
            labels = []
            for m in range(skip,limit):
                a = np.flatnonzero((masks==m)&(score==margin[m]))[0]
                label = pairs[a] if code[a]==m else pairs[a,::-1]
                labels.append(label.tolist())
            best = dict(gap=gap,detectors=list(ids),pairs=labels)
    return dict(**best,count=count)


def axes(adj):
    """Regular directions are cyclic permutations of (0, ±1, ±phi)."""
    u,v = [],[]
    for r,a,b in product(range(3),[-1,1],[-1,1]):
        u.append(np.roll([0,a,0],r))
        v.append(np.roll([0,0,b],r))
    u,v = np.array(u),np.array(v)
    p = u+(1+np.sqrt(5))/2*v
    gram = p@p.T
    def assign(ids):
        i = len(ids)
        if i==len(adj):
            return ids
        for j in range(len(adj)):
            if j not in ids and all((gram[j,k]>0)==adj[i,l] for l,k in enumerate(ids)):
                success = assign(ids+[j])
                if success:
                    return success
    index = assign([])
    return u[index],v[index]


def positive(a,b):
    """Sign of a + b sqrt(5), with arbitrary precision integers."""
    a,b = int(a),int(b)
    if b==0:
        return a>0
    if b>0:
        return a>=0 or a*a<5*b*b
    return a>0 and a*a>5*b*b


def verify(y,u,v,points,gap):
    """Each entry of the unnormalized delay array has form (a+b sqrt(5))/2."""
    p = np.asarray(points,dtype=np.int64)
    if p.shape!=(len(y),4) or not np.all(np.abs(p)<10**10):
        raise ValueError('bad coordinate range')
    if (u.shape!=(12,3) or v.shape!=(12,3) or not np.isin([u,v],[-1,0,1]).all()
            or not np.all((u*u).sum(axis=1)==1) or not np.all((v*v).sum(axis=1)==1)
            or np.any(u*v)):
        raise ValueError('unequal axes')
    a = 2*p[:,0,None]-p[:,1:]@(2*u+v).T
    b = -p[:,1:]@v.T
    i,k,j = np.where(y[:,None]-y[None,:]>=gap)
    if not all(positive(x,z) for x,z in zip(a[i,j]-a[k,j],b[i,j]-b[k,j])):
        raise ValueError('failed comparison')
    return len(i)


def construct(y,u,v,gap):
    """Find a witness numerically. Credit only comparisons verified afterwards."""
    n = len(y)
    matrix = np.column_stack((np.ones(12),-u-(1+np.sqrt(5))/2*v))
    i,k,j = np.where(y[:,None]-y[None,:]>=gap)
    rows = np.arange(len(i))[:,None]+np.zeros(8,int)
    cols = np.column_stack((4*i[:,None]+np.arange(4),4*k[:,None]+np.arange(4)))
    lhs = csr_matrix((np.c_[-matrix[j],matrix[j]].ravel(),(rows.ravel(),cols.ravel())),
                     shape=(len(i),4*n))
    res = linprog(np.zeros(4*n),A_ub=lhs,b_ub=-np.ones(len(i)),bounds=(None,None),method='highs')
    if not res.success:
        raise ValueError(res.message)
    points = np.rint(res.x.reshape(n,4)*100).astype(np.int64)
    count = verify(y,u,v,points,gap)
    return dict(gap=gap,comparisons=count,points=points.tolist())


def limits(y):
    out = {}
    for k in range(4,13):
        out[str(k)] = splits(y,k)
        if out[str(k)]['gap']==0:
            break
    return out


def reversal(y,opposite):
    """Find two opposed pairs with reversed strict order. Require all eight labels."""
    pairs = [(j,int(k)) for j,k in enumerate(opposite) if j<k]
    best = dict(gap=0)
    for p,q in combinations(pairs,2):
        labels = y[:,p+q]
        margins = ((labels[:,None]-labels[None,:])*[1,1,-1,-1]).min(axis=2)
        missed = (labels>WINDOW).any(axis=1)
        margins[missed,:] = margins[:,missed] = 0
        i,j = np.unravel_index(margins.argmax(),margins.shape)
        if margins[i,j]>best['gap']:
            best = dict(gap=int(margins[i,j]),columns=list(p+q),rows=[int(i),int(j)],
                        labels=labels[[i,j]].astype(int).tolist())
    return best


def run():
    data = json.loads((HERE/'delay_readings.json').read_bytes())
    loop = table(data,'loops')[0]
    u0,v0,_ = recover(loop[:24])
    u,v = axes(v0==1)
    out = dict(units=u.tolist(),golden=v.tolist())
    for stat,gap in [('observed',9),('odds',6)]:
        y = table(data,'loops',stat)[0]
        out[stat] = dict(splits=limits(y),resolved=splits(y,4,resolved=True),
                         all_signs=splits(y,4,uniform=True),chart=construct(y,u,v,gap))
        cross = reversal(y,u0.argmin(axis=1))
        out[stat]['reversal'] = cross
        if gap!=cross['gap']+1:
            out[stat]['tight'] = construct(y,u,v,cross['gap']+1)
    single = []
    for y,g in zip(np.split(loop,4),[6,4,4,7]):
        single.append(dict(splits=limits(y),chart=construct(y,u,v,g)))
    out['individual'] = single
    return out


if __name__=='__main__':
    doc = run()
    (HERE/'delay_order.json').write_text(json.dumps(doc,indent=2,allow_nan=False)+'\n')
    for r in [doc['observed'],doc['odds'],*doc['individual']]:
        print({k:q['gap'] for k,q in r['splits'].items()},r['chart']['comparisons'])
