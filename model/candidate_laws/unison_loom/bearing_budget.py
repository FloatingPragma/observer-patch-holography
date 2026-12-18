"""Test a three-dimensional comoving reading with freely chosen radial positions."""
import json
import numpy as np
from scipy.sparse.csgraph import shortest_path

from ..unison.round_screen.geometry import chart
from . import surface,reader,reach
from .field_tag import predict
from .later import changes,alternative
from .latency import packet
from .later import verified
from .law import HERE,BOOKINGS


def separation(src,target):
    """Certify a lower bound on sin(min(angle,pi/2)) by planar separation."""
    if np.all(src@target<=-1.e-10):
        return 1.
    planar = src-np.outer(src@target,target)
    # Test vertex normals and normals to projected sides in the target's tangent plane.
    sides = np.roll(planar,-1,axis=0)-planar
    normals = np.cross(sides,target)
    choices = np.vstack((planar,normals,-normals))
    lengths = np.linalg.norm(choices,axis=1)
    normals = choices[lengths>1.e-6]/lengths[lengths>1.e-6,None]
    if np.max(abs(normals@target))>1.e-8:
        raise ValueError('ill-conditioned certificate')
    return max(0.,float((normals@src.T).min(axis=1).max()))


AREA = 1.6309682414
GAMMA = float(np.sqrt(4*np.pi/(320*AREA)))


def test_map(info,B,rows):
    view = reader.layout(info)
    slow = surface.frame(info)['V'][:,:3]
    slow = slow/np.linalg.norm(slow,axis=1)[:,None]
    C = (B!=0).astype(int)
    d = shortest_path((C.T@C)>0,directed=False,unweighted=True)
    selected = [e for t,e,b in rows if 8<=t+1<=22]
    remote = np.all([d[C[e].astype(bool)].min(axis=0)>=2 for e in selected],axis=0)
    result = {}
    bounds = np.ones((len(selected),len(d)))
    for name,xyz in [('round',chart(info['faces']).xyz),('slow',slow)]:
        checks = []
        for k,e in enumerate(selected):
            for i in view.pair[e]:
                for g in np.flatnonzero(remote):
                    y = separation(xyz[info['faces'][i]],xyz[g])
                    bounds[k,g] = min(bounds[k,g],y)
                    checks.append((y,e,int(i),int(g)))
        worst = min(checks)
        result[name] = dict(lower=worst[0],seam=worst[1],home=worst[2],target=worst[3])
    item = dict(corners=int(remote.sum()),pairs=2*len(selected)*int(remote.sum()),limits=result)
    if bounds.min()<.24:
        raise ValueError('bearing premise fails')
    return item,bounds,remote


def bulk_masks(bounds,remote,rows):
    launch = np.array([t for t,e,b in rows])
    labels = np.arange(reach.END)[:,None]
    for r in [.25,.5,.75]:
        allowed = np.broadcast_to(remote,(reach.END,len(remote))).copy()
        for t,sine in zip(launch,bounds,strict=True):
            light = np.maximum(0,np.exp(-GAMMA*t)-np.exp(-GAMMA*labels))
            allowed &= ((sine-1.e-6)*r>light)
        yield str(r),allowed


def panel(info,tape,j,rows,bounds,remote):
    mesh = reader.layout(info)
    z = np.sqrt(reader.S)*(tape['lo'][0]-tape['hi'][0])/2
    base,truth,labels = changes(j[:reach.END],rows)
    means = np.stack([predict(mesh,z,alternative(base,rows,y)) for y in labels])
    raw = tape['rate'][:reach.END]
    tests = {}
    for name,mask in bulk_masks(bounds,remote,rows):
        x = means[:,mask]
        score = -reader.S/2*np.sum((x-raw[mask])**2,axis=(1,2))
        tests[name] = dict(scores=(score-score[0]).tolist(),reports=int(mask.sum()),
                           spread=float(reader.S/2*np.sum((x-x.mean(axis=0))**2)/len(x)))
    return dict(truth=truth,tests=tests)


def run():
    report = json.loads((HERE/'reach.json').read_bytes())
    maps = {}
    data = {}
    for l,s in BOOKINGS:
        if l!=2:
            continue
        key = f'L2-{s}'
        info,tape,_,j,_,_,_,B = packet(key)
        rows = [r for r in verified(info,tape)[1] if 8<=r[0]+1<=22]
        item,bounds,remote = test_map(info,B,rows)
        data[key] = panel(info,tape,j,rows,bounds,remote)
        if item['corners']*44!=report['results'][key]['tests']['distant']['reports']:
            raise ValueError('listener mismatch')
        maps[key] = item
    return dict(maps=maps,gamma=GAMMA,area=AREA,matched_radius=report['fraction']/.24,
                lower_rate_radius=report['lower_rate_fraction']/.24,
                controls=data,all=reach.rank(list(data.values())),
                shorter=reach.rank([r for k,r in data.items() if k!='L2-6093']))


if __name__=='__main__':
    data = run()
    (HERE/'bearing_budget.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    print(data['all'],data['shorter'],data['matched_radius'],data['lower_rate_radius'])
