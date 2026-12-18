"""An operational bound on a shared change of phase during one crossing."""
import heapq
import json

import numpy as np

from ..chime import sphere
from . import clock_fit as cf
from .law import HERE, BOOKINGS
from .reader import H, layout
from .score import WINDOW


def path_lengths(info,stop=WINDOW):
    """Independent permutation and crossing count from paired load records."""
    mesh = layout(info)
    words = sphere._codes(info).reshape(mesh.n,-1,3).astype(int)
    rows = []
    for frame in words.transpose(1,0,2)[:stop]:
        owner = np.arange(mesh.n)
        count = np.zeros(mesh.n,dtype=int)
        for stage in mesh.visits:
            a,b = mesh.pair[stage].T
            code = frame[a,mesh.slot[stage,0]]
            move = (code//27 != code//3%3) & ((code//27+code//9%3)%2==1)
            i,j = a[move],b[move]
            count[owner[i]] += 1
            count[owner[j]] += 1
            owner[i],owner[j] = owner[j],owner[i]
        measured = (frame//27!=frame//3%3).any(axis=1)
        if np.any(count[owner[~measured]]):
            raise ValueError('travelling reference survived a read')
        rows.append(np.stack([owner[measured],count[owner[measured]]],axis=1))
    return np.concatenate(rows)


def sample(key,manifest):
    info = cf.receive(HERE/'records'/key)[0]
    rows = cf.observations(key,manifest)
    origin,count = path_lengths(info).T
    if not np.array_equal(origin,rows['origin']) or not np.array_equal(count==0,rows['stay']):
        raise ValueError('disagreement on the travelled path')
    return rows,count


def phases(d):
    moving = (~d['stay']).astype(float)
    return np.column_stack([d['age']-moving,moving])


def upper_bound(d):
    """Concave log tangent with a uniform quadratic remainder for each sign."""
    a = phases(d)
    level = np.where(d['plus'],d['offset'],1-d['offset'])
    cross = np.where(d['plus'],d['cross'],-d['cross'])
    amplitude = abs(cross)
    def high(x0,x1,y0,y1):
        centre = np.pi*np.array([x1+x0,y1+y0])
        radius = np.pi*np.array([x1-x0,y1-y0])
        turns = a@centre
        z = cross*np.exp(-1j*turns)
        p = level+z.real
        if np.any(p<=0):
            raise ArithmeticError('nonpositive centre probability')
        width = a@radius
        coarse = np.minimum(level+amplitude,p+amplitude*width)
        first = np.log(coarse).sum()
        slope = (z.imag/p)@a
        second = np.log(p).sum()+abs(slope)@radius+.5*np.sum(amplitude*width**2/p)
        return float(min(first,second))
    return high


def profile(d,reference,depth=13):
    """Outer lower bound for the phase ratio over the no-extra-turn triangle."""
    gain = cf.score(d,reference)
    high = upper_bound(d)
    queue = [(0.,0,0.,1.,0.,1.)]
    visits = 0
    while queue:
        lower,neg,x0,x1,y0,y1 = heapq.heappop(queue)
        visits += 1
        if high(x0,x1,y0,y1) < gain+np.log(.05)-1.e-7:
            continue
        if neg == -depth:
            break
        for u,v in ((x0,(x0+x1)/2),((x0+x1)/2,x1)):
            for r,s in ((y0,(y0+y1)/2),((y0+y1)/2,y1)):
                if r<=v:
                    heapq.heappush(queue,(r/v,neg-1,u,v,r,s))
    else:
        raise ArithmeticError('reference point missing')
    return dict(signs=len(d),single=int(sum(~d['stay'])),stay=int(sum(d['stay'])),
                older_single=int(sum((~d['stay']) & (d['age']>1))),
                log_reference=gain,depth=depth,visited=visits,ratio_min=lower,
                beta_max=float(np.sqrt(1-lower**2)),box=[x0,x1,y0,y1])


def placement(info):
    # Determine covered pairs directly from service outcomes, even after 24.
    mesh = layout(info)
    triangles = np.array(info['faces'])
    data = sphere._codes(info).reshape(mesh.n,-1,3)
    active = (data//27 != data//3%3).any(axis=2).T
    end = np.nonzero(active)[1]
    origin,count = path_lengths(info,stop=None).T
    allpairs = {tuple(row) for row in mesh.pair}
    adjacent = {tuple(sorted((f[i],f[i-1]))) for f in triangles for i in range(3)}
    for i,j in allpairs:
        opposite = sorted(set(triangles[i])^set(triangles[j]))
        if len(opposite)!=2 or tuple(opposite) in adjacent:
            raise ValueError('opposite vertex supports overlap')
    out = {}
    for name,t in [('forecast',WINDOW),('complete',len(active))]:
        used = int(active[:t].sum())
        seen = {}
        for a,b,n,write in zip(origin[:used],end[:used],count[:used],
                               np.nonzero(active[:t])[0]+1,strict=True):
            if n==1:
                seen.setdefault(tuple(sorted((int(a),int(b)))),[int(write),int(a),int(b)])
        if not set(seen).issubset(allpairs):
            raise ValueError('unknown single crossing')
        degree = np.bincount(np.array(list(seen)).ravel(),minlength=mesh.n)
        full = set(np.flatnonzero(degree==3))
        def incident(group):
            return [e for e in sorted(seen) if set(e)&group]
        edges = incident(full)
        witness = None
        for vertex in range(mesh.corners):
            group = set(np.flatnonzero((triangles==vertex).any(axis=1)))
            if group.issubset(full) and len(incident(group))==2*len(group):
                witness = dict(vertex=vertex,homes=sorted(map(int,group)),
                               paths=[seen[e] for e in incident(group)])
                break
        out[name] = dict(distinct=len(seen),saturated=len(full),incident=len(edges),
                         bound=float(np.sqrt(3)/2*len(full)/len(edges)),witness=witness)
    return out


def run():
    book = json.loads((HERE/'manifest.json').read_bytes())
    ref = json.loads((HERE/'clock_fit.json').read_bytes())
    reference = ref['calibration']['theta']
    by_key = {f'L{l}-{s}':sample(f'L{l}-{s}',book) for l,s in BOOKINGS if l==2}
    fac = json.loads((HERE/'facets.json').read_bytes())['5']['groups']['L2']
    per = 4*H*np.sqrt(fac['speed2'])
    result = dict(reference=reference,omit=ref['omit'],travel_per_write=float(per),
                  min_centre_beta=float(1/(np.sqrt(3)*per)),
                  counts={k:np.bincount(t).tolist() for k,(_,t) in by_key.items()})
    result['placement'] = {k:placement(cf.receive(HERE/'records'/k)[0]) for k in by_key}
    for name in ['all','shorter','first']:
        rows = np.concatenate([d[n<=1] for k,(d,n) in by_key.items()
                               if name!='shorter' or k!=ref['omit']])
        if name=='first':
            rows = rows[rows['write']==1]
        result[name] = profile(rows,reference)
    return result


if __name__=='__main__':
    report = run()
    (HERE/'carriage.json').write_text(json.dumps(report,allow_nan=False,indent=2)+'\n')
    print(report)
