"""An independent pair of electric readouts for the same angle questions."""
import json
import numpy as np

from . import reach, reader
from .delay_readings import pair
from .profile_readings import AXIS_FLOOR, HERE, KEYS, WINDOW, packet, assignments, compress


def read(key):
    info,tape,_,j,o,c,_,B = packet(key)
    cos,hops,part = assignments(info,B)
    n = WINDOW-1
    bins = np.unique(part[:,12:][hops[part[:,12:]]>=2])
    selected = np.searchsorted(bins,part)
    ok = np.isin(part,bins)
    count = np.bincount(selected[ok])
    size = len(count)
    w = np.zeros((n,size,len(B)))
    offset = np.zeros((n,size))
    guide = np.zeros_like(offset)
    z = (tape['lo'][0]-tape['hi'][0])/np.sqrt(12)
    shift = np.cumsum(j[:n],axis=0)
    issued = c[:n]-shift
    received = o[1:1+n]-shift
    if received.shape!=issued.shape or np.any(ok[:,:12]):
        raise ValueError('incomplete electric readings')
    for s in range(12):
        choices,truth = pair(z,np.flatnonzero(B[:,s]))
        estimates = []
        for x in choices:
            means = reach.independent(info,x,j[:n])
            signal = (2*means[:,:,1]-3*means[:,:,3])/5
            estimates.append(-reader.H*np.cumsum(signal@B.T,axis=0))
        a,b = estimates
        corners = np.flatnonzero(ok[s])
        ids = selected[s,corners]
        edges = np.nonzero(B[:,corners].T)[1].reshape(len(ids),6)
        diff = (b-a)[:,edges]
        norm = np.linalg.norm(diff,axis=2)
        d = diff/np.maximum(norm[:,:,None],AXIS_FLOOR)
        d[norm<=AXIS_FLOOR] = [1.,0.,0.,0.,0.,0.]
        d *= (2*truth-1)
        np.add.at(w,(slice(None),ids[:,None],edges),d)
        mid = (a+b)/2
        for out,value in [(offset,mid),(guide,estimates[truth]-mid)]:
            out += ((value[:,edges]*d).sum(axis=2)/np.sqrt(3))@np.eye(size)[ids]
    offset /= count
    w /= count[:,None]
    def observe(values):
        return (w@values[:,:,None])[:,:,0]/np.sqrt(3)
    v = w@w.transpose(0,2,1)
    return dict(writes=n,count=count.tolist(),cos=cos[bins].tolist(),hops=hops[bins].tolist(),
                guide=compress(guide/count),offset=compress(offset),
                closing=compress(observe(issued)-offset),opening=compress(observe(received)-offset),
                covariance=compress(v[(slice(None),)+np.triu_indices(size)]))


if __name__=='__main__':
    data = {k:read(k) for k in KEYS[4:]}
    (HERE/'profile_electric.json').write_text(json.dumps(data,separators=(',',':'),
        allow_nan=False).replace('],[','],\n[')+'\n')
    for k,x in data.items():
        print(k,x['writes'],np.shape(x['closing']),np.shape(x['covariance']))
