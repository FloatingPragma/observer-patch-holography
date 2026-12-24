"""Can distant loop reports depend on a late repair for any de Sitter tick rate?"""
from itertools import combinations
import json
import numpy as np

from ..unison.round_screen.geometry import chart
from . import bearing_budget as bb, later, reach, reader, surface
from .field_tag import predict
from .latency import packet
from .law import BOOKINGS, HERE


def chords(info,launches,remote):
    """Unit chord lower bounds over both incident triangles and both sky maps."""
    mesh = reader.layout(info)
    slow = surface.frame(info)['V'][:,:3]
    slow = slow/np.linalg.norm(slow,axis=1)[:,None]
    rounded = chart(info['faces']).xyz
    result = np.zeros((len(launches),len(remote)))
    for i,(_,e,_) in enumerate(launches):
        for f in np.flatnonzero(remote):
            limits = []
            for directions in (slow,rounded):
                target = directions[f]
                for home in mesh.pair[e]:
                    src = directions[info['faces'][home]]
                    # Normalization can only make a negative dot product more negative.
                    upper = float(np.max(src@target))
                    if upper>=-1.e-8:
                        k = max(0.,bb.separation(src,target)-1.e-6)
                        upper = np.sqrt(1-k*k)
                    limits.append(np.sqrt(max(0.,2-2*(upper+1.e-6))))
            result[i,f] = min(limits)
    return result


def select(distances):
    """Largest common 0.75 R mask. Use the first maximizing triple in order."""
    choices = combinations(range(len(distances)),3)
    return max(choices,key=lambda c:np.count_nonzero(distances[list(c)].min(axis=0)*.75>1))


def trial(key,check):
    info,tape,_,j,_,_,_,B = packet(key)
    all_rows = [r for r in later.verified(info,tape)[1] if 8<=r[0]+1<=22]
    _,_,remote = bb.test_map(info,B,all_rows)
    distances = chords(info,all_rows,remote)
    pick = select(distances)
    rows = [all_rows[i] for i in pick]
    low = distances[list(pick)].min(axis=0)
    base,truth,labels = later.changes(j[:reach.END],rows)
    mesh = reader.layout(info)
    z = np.sqrt(reader.S)*(tape['lo'][0]-tape['hi'][0])/2
    means = []
    for label in labels:
        flux = later.alternative(base,rows,label)
        means.append(predict(mesh,z,flux))
        if check:
            second = reach.independent(info,z,flux)
            np.testing.assert_allclose(second,means[-1],atol=2.e-7,rtol=0)
    raw = tape['rate'][:reach.END]
    tests = {}
    for radius in [.5,.6,.75,1.]:
        keep = low*radius>1
        x = np.stack(means)[:,:,keep]
        diff = x-x[0]
        score = reader.S*np.sum(diff*(raw[:,keep]-x[0]-.5*diff),axis=(1,2,3))
        tests[str(radius)] = dict(scores=score.tolist(),corners=np.flatnonzero(keep).tolist(),
            reports=int(keep.sum()*reach.END),tail=int(sum(score>=score[truth]-1.e-8)),
            spread=float(reader.S/2*np.sum((x-x.mean(axis=0))**2)/len(x)))
    return dict(events=[[t+1,e] for t,e,b in rows],truth=truth,tests=tests)


def run(check=True):
    records = {f'L2-{s}':trial(f'L2-{s}',check) for l,s in BOOKINGS if l==2}
    return dict(records=records,all=reach.rank(list(records.values())),
                shorter=reach.rank([v for k,v in records.items() if k!='L2-6093']))


if __name__=='__main__':
    result = run()
    (HERE/'outer_sky.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    for key,x in result['records'].items():
        print(key,x['events'],[(len(t['corners']),t['tail']) for t in x['tests'].values()])
    print(result['all'],result['shorter'])
