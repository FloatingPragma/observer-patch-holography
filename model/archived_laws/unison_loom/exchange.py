"""Clock comparisons that eliminate the unknown starting dates of the homes."""
import json
from collections import deque
import numpy as np
from flint import arb,acb,ctx
from scipy.sparse.csgraph import connected_components

from . import travel
from .exchange_calibration import PAD
from .travel import HERE,KEYS

LOW,HIGH = .5,.55


def reciprocal(d):
    source,end,write = d['origin'],d['end'],d['write']
    lookup = {(s,x):k for k,(s,x) in enumerate(zip(write,source,strict=True))}
    if len(lookup)!=len(d):
        raise ArithmeticError('duplicate origin')
    out = []
    for k,(s,x,y) in enumerate(zip(write,source,end,strict=True)):
        if x<y and end[lookup[s,y]]==x:
            out.append([k,lookup[s,y]])
    return np.asarray(out,int).reshape(-1,2)


def clock(d):
    # Two independent stationary settings fix a common one-period phase.
    ids = np.flatnonzero(d['stay'] & (d['age']==1))
    c = d['cross'][ids]
    det = (c[:,None]*c.conj()).imag
    i,j = np.unravel_index(np.argmax(det),det.shape)
    if det[i,j]<.001 or max(abs(c))>1:
        raise ArithmeticError('no hand calibration')
    return dict(rows=ids[[i,j]].tolist(),det=float(det[i,j]))


def guaranteed(d):
    """No smaller nonnegative duration has the same probability.

    For initially stationary hands allow only the final increment to shorten.
    Endpoints in phase suffice, since each whole angle interval is below pi.
    """
    masks = np.zeros((len(d),2),bool)
    with ctx.workprec(100):
        for i,row in enumerate(d):
            if row['origin']==row['end']:
                continue
            c = acb(complex(row['cross']))
            a = int(row['age'])
            for k,b in enumerate((a,1)):
                if b>=11 or (a*55-(2*a-b)*25)>=310:
                    continue
                left = (c*acb(0,-arb(55)*a/100).exp()).imag
                right = (c*acb(0,-arb(2*a-b)/4).exp()).imag
                masks[i,k] = ((left>PAD and right>PAD) or
                              (left<-PAD and right<-PAD))
    return masks


def path(d,ids,start,goal):
    outgoing = [[] for _ in range(320)]
    for k in ids:
        outgoing[d['origin'][k]].append(int(k))
    visit = {start:[]}
    todo = deque([start])
    while todo:
        i = todo.popleft()
        if i==goal:
            return visit[i]
        for k in outgoing[i]:
            j = int(d['end'][k])
            if j not in visit:
                visit[j] = visit[i]+[k]
                todo.append(j)
    return None


def graph(d,mask,opposite):
    ids = np.flatnonzero(mask)
    i,j = d['origin'][ids],d['end'][ids]
    adj = np.zeros((320,320),bool)
    adj[i,j] = True
    _,label = connected_components(adj,connection='strong')
    at = label==label[0]
    dest = int(opposite[0])
    group = np.bincount(label)
    nopp = int((label==label[opposite]).sum()//2)
    return dict(arcs=len(ids),internal=int(sum(label[i]==label[j])),
                sizes=sorted(group[group>1].tolist(),reverse=True),at0=int(at.sum()),
                opposites=nopp,other=dest,there=path(d,ids,0,dest),back=path(d,ids,dest,0))


def summary(key,d):
    opp = np.array(json.loads((HERE/'cutoff_dimension.json').read_bytes())[
                   'histories'][key]['rows'])[:,1]
    if not np.array_equal(opp[opp],np.arange(320)):
        raise ArithmeticError('broken pairing')
    check = json.loads((HERE/'exchange_calibration.json').read_bytes())[key]
    if check['count']!=len(d) or check['error']>=PAD:
        raise ValueError('check coefficient enclosures')
    both = guaranteed(d)
    focus = both[:,0]
    candidates = dict(full=focus,terminal=both[:,1],first=focus&(d['write']==1),
                      early=focus&(d['write']<=24),one=focus&(d['age']==1))
    g = {tag:graph(d,keep,opp) for tag,keep in candidates.items()}
    pairs = reciprocal(d)
    ids = np.union1d(np.flatnonzero(both[:,1]),np.flatnonzero(focus))
    fixed = clock(d)
    witness = np.union1d(np.asarray(fixed['rows']),ids)
    # Indices are the order of the conditional sign list for that sphere.
    return dict(clock=fixed,total=len(d),pairs=len(pairs),
                one_pair=int((d['age'][pairs]==1).all(1).sum()),
                graphs=g,rows={int(k):[int(d[t][k]) for t in ['origin','end','write','age','plus']]+
                         [int(v) for v in both[k]] for k in witness})


def run():
    out = {}
    for key in KEYS:
        out[key] = result = summary(key,travel.prep(key)[-1])
        print(key,result['clock'])
        for tag,row in result['graphs'].items():
            print(tag,row['arcs'],row['at0'],row['opposites'],row['sizes'][:3])
    return out


if __name__=='__main__':
    (HERE/'exchange.json').write_text(json.dumps(run(),separators=(',',':')).replace('],','],\n')+'\n')
