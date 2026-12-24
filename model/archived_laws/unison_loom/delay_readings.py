"""When can two receivers first distinguish which of two opening settings was used?"""
import json
from math import log

import numpy as np
from scipy.special import ndtr, ndtri
from scipy.sparse.csgraph import shortest_path

from . import field_tag, reach, reader
from .latency import packet
from .law import BOOKINGS, HERE

WINDOW = 44
BIN = 2.**-40
KEYS = [f'L{l}-{s}' for l,s in BOOKINGS]


def pair(z,sites):
    """Share four relative parities and keep one bit for checking only."""
    u = 2*ndtr(abs(z[sites]))-1
    if len(u)!=5 or not np.all((u>0)&(u<1)):
        raise ValueError('need five resolved opening contrasts')
    bits = np.floor(2*u).astype(int)
    remainder = (np.floor((u-.5*bits)/BIN)+.5)*BIN
    panel = np.tile(z,(2,1))
    for k in (0,1):
        panel[k,sites] = np.sign(z[sites])*ndtri((1+remainder+.5*(bits^bits[0]^k))/2)
    return panel,int(bits[0])


def groups(B):
    graph = (B!=0).astype(int)
    roots = np.flatnonzero(graph.sum(axis=0)==5)
    if not np.array_equal(roots,np.arange(12)):
        raise ValueError('unexpected corner labels')
    dist = shortest_path(graph.T@graph,unweighted=True).astype(int)
    near = dist[roots]==dist[roots].min(axis=0)
    corners = near & (near.sum(axis=0)==1)
    incident = (corners@graph.T)>0
    seams = incident & (incident.sum(axis=0)==1)
    return corners,seams,dist


def meter(loops,j,B):
    z = (2*loops[:,:,1]-3*loops[:,:,3])/5
    return np.cumsum(j-reader.H*z@B.T,axis=0)


def contrast(observed,options):
    """Unit projection, equal error at every label, including before either setting matters."""
    delta = (options[1]-options[0]).reshape(len(observed),-1)
    y = (observed-options.mean(axis=0)).reshape(delta.shape)
    size = np.linalg.norm(delta,axis=1)
    good = size>1.e-10
    direction = np.zeros_like(delta)
    direction[good] = delta[good]/size[good,None]
    direction[~good,0] = 1
    return np.sum(y*direction,axis=1)*np.sqrt(reader.S),.5*np.sum(delta*direction,axis=1)*np.sqrt(reader.S)


def events(x):
    """A threshold per sequence. Test all possible starts in both directions."""
    t = len(x)
    sums = np.vstack([x,-x])-.5
    total = np.cumsum(sums,axis=1)
    best = total-np.minimum.accumulate(np.column_stack((np.zeros(2),total[:,:-1])),axis=1)
    best = np.maximum(best,0.)
    return np.where(best[0]>=best[1],best[0],-best[1])


def detect(score,cut):
    found = np.flatnonzero(abs(score)>=cut)
    return 0 if not len(found) else int((found[0]+1)*np.sign(score[found[0]]))


def stop(x,gap,truth):
    cut = log(40*len(x))
    return dict(observed=detect(events(x),cut),
                odds=detect(np.cumsum(2*gap*x),log(19)),
                template=detect(events(gap),cut),
                noise=detect(events(x-(2*truth-1)*gap),cut))


def trial(key):
    info,tape,_,j,_,c,_,B = packet(key)
    j = j[:WINDOW]
    n = len(j)
    mesh = reader.layout(info)
    corners,seams,dist = groups(B)
    settings = (tape['lo'][0]-tape['hi'][0])*np.sqrt(reader.S)/2
    exact = reach.independent(info,settings,j)
    raw = {'loops':tape['rate'][:n],'electric':c[:n]}
    panels = {'loops':corners,'electric':seams}
    actual = {'loops':exact,'electric':meter(exact,j,B)}
    output = []
    for source in range(12):
        sites = np.flatnonzero(B[:,source])
        candidates,truth = pair(settings,sites)
        forecast = np.array([field_tag.predict(mesh,z,j) for z in candidates])
        distance = dist[(B[sites]!=0).any(axis=0)].min(axis=0)
        early = np.arange(n)[:,None]<distance
        if np.any(forecast[0,early]!=forecast[1,early]):
            raise ValueError('changed earlier loop')
        # Without the gradient every other link has identical opening and drive.
        # Check directly through the first few steps.
        off = [field_tag.predict(mesh,z,j[:3],force=False) for z in candidates]
        if np.any(off[0][:,distance>0]!=off[1][:,distance>0]):
            raise ValueError('remote response without force')
        values = {'loops':forecast,'electric':np.array([meter(y,j,B) for y in forecast])}
        result = dict(source=source,truth=truth,sites=sites.tolist())
        for name,options in values.items():
            result[name] = []
            for use in panels[name]:
                x,gap = contrast(raw[name][:,use],options[:,:,use])
                residual,_ = contrast(actual[name][:,use],options[:,:,use])
                record = stop(x,gap,truth)
                if record['noise']!=detect(events(x-residual),log(40*n)):
                    raise ValueError('sensitive noise control')
                result[name].append(dict(**record,reading=np.round(x,8).tolist(),
                                          half_gap=np.round(gap,8).tolist()))
            result[name+'_error'] = float(np.max(abs(actual[name]-options[truth])))
        output.append(result)
    return dict(writes=n,corner_sets=[np.flatnonzero(g).tolist() for g in corners],
                seam_sets=[np.flatnonzero(g).tolist() for g in seams],questions=output)


def run():
    return {k:trial(k) for k in KEYS}


if __name__=='__main__':
    data = run()
    for k,v in data.items():
        for name in ['loops','electric']:
            a = v['questions']
            signs = np.array([2*q['truth']-1 for q in a])
            def read(stat):
                return np.array([[d[stat] for d in q[name]] for q in a])
            y = read('observed')*signs[:,None]
            print(k,name,len(v['corner_sets'][0]),len(v['seam_sets'][0]),
                  'right, wrong, missed, noise',int((y>0).sum()),int((y<0).sum()),
                  int((y==0).sum()),np.count_nonzero(read('noise')),
                  'max error',max(q[name+'_error'] for q in a))
    body = json.dumps(data,separators=(',',':'),allow_nan=False)
    (HERE/'delay_readings.json').write_text(body.replace('{"observed"', '\n{"observed"')+'\n')
