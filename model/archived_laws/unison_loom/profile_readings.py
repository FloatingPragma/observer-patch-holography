"""Per-corner directional comparison. Use every loop label, including before support."""
import json
import numpy as np

from . import field_tag, reader
from .delay_chart import HERE, KEYS, WINDOW, packet, chart
from .delay_readings import groups, pair


# Normalizing much smaller vectors magnifies arithmetic differences in the
# two implementations. Keep the report with a fixed first-component axis.
AXIS_FLOOR = 1.e-6


def assignments(info,B):
    xyz = chart(info['faces']).xyz
    gram = xyz[:12]@xyz.T
    _,_,dist = groups(B)
    levels,indices = np.unique(-np.round(gram,10),return_inverse=True)
    indices = indices.reshape(gram.shape)
    hops = np.array([dist[:12][indices==i][0] for i in range(len(levels))])
    if not np.array_equal(dist[:12],hops[indices]):
        raise ValueError('same angle at different hop count')
    return -levels,hops,indices


def projections(info,tape,j,B,n):
    mesh = reader.layout(info)
    z = (tape['lo'][0]-tape['hi'][0])*np.sqrt(reader.S)/2
    for source in range(12):
        panels,truth = pair(z,np.flatnonzero(B[:,source]))
        a,b = [field_tag.predict(mesh,x,j[:n]) for x in panels]
        length = np.linalg.norm(b-a,axis=2)
        direction = (b-a)/np.maximum(length[:,:,None],AXIS_FLOOR)
        direction[length<=AXIS_FLOOR] = [1.,0.,0.,0.]
        yield (2*truth-1)*direction,(a+b)/2,(a,b)[truth]


def compress(x):
    return np.round(x,12).tolist()


def read(key):
    info,tape,_,j,_,_,_,B = packet(key)
    n = min(len(j),WINDOW)
    cos,hops,part = assignments(info,B)
    size = len(cos)
    count = np.bincount(part.ravel())
    w = np.zeros((n,size,len(part[0]),4))
    offset = np.zeros((n,size))
    guide = np.zeros_like(offset)
    def project(d,x):
        return (d*x).sum(axis=2)/np.sqrt(3)
    for s,(d,mid,selected) in enumerate(projections(info,tape,j,B,n)):
        k = part[s]
        w[:,k,np.arange(len(k)),:] += d
        group = np.eye(size)[k]
        offset += project(d,mid)@group
        guide += project(d,selected-mid)@group
    w = w.reshape(n,size,-1)/count[:,None]
    offset /= count
    v = w@w.transpose(0,2,1)
    raw = (w@tape['rate'][:n].reshape(n,-1,1))[:,:,0]/np.sqrt(3)
    return dict(writes=n,cos=cos.tolist(),hops=hops.tolist(),count=count.tolist(),
                guide=compress(guide/count),raw=compress(raw),centred=compress(raw-offset),
                covariance=compress(v[(slice(None),)+np.triu_indices(size)]))


def run():
    return {k:read(k) for k in KEYS if k.startswith('L2-')}


if __name__=='__main__':
    data = run()
    (HERE/'profile_readings.json').write_text(json.dumps(data,separators=(',',':'),
        allow_nan=False).replace('],[','],\n[')+'\n')
    for k,x in data.items():
        print(k,x['writes'],np.shape(x['centred']),np.shape(x['covariance']))
