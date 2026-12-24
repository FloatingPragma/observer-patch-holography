"""Can a detector across the survey identify the opening at corner zero?"""
import json
import numpy as np
from scipy.special import ndtr, ndtri

from .profile_readings import HERE, KEYS, WINDOW, packet, assignments, reader
from .delay_readings import BIN, meter
from .reach import independent


def word(tape,sites):
    z = (tape['lo'][0]-tape['hi'][0])/np.sqrt(12)
    u = 2*ndtr(np.abs(z[sites]))-1
    actual = int((u>=.5)@(1<<np.arange(5)))
    bins = (np.floor(np.remainder(u,.5)/BIN)+.5)*BIN
    solutions = np.tile(z,(32,1))
    bits = (np.arange(32)[:,None]>>np.arange(5))%2
    solutions[:,sites] = np.sign(z[sites])*ndtri((1+bins+.5*bits)/2)
    return actual,solutions


def evaluate(key):
    info,tape,_,j,o,c,_,B = packet(key)
    cos,hops,part = assignments(info,B)
    far = np.flatnonzero(part[0]==len(cos)-2)
    sites = np.flatnonzero(B[:,0])
    edges = np.flatnonzero(np.any(B[:,far]!=0,axis=1))
    if len(far)!=5 or min(far)<12 or len(sites)!=5:
        raise ValueError('wrong support')
    true,settings = word(tape,sites)
    def select(loops,closing,opening):
        vals = {}
        for label,p in [('early',slice(0,6)),('late',slice(WINDOW-6,WINDOW))]:
            q = p if label=='early' else slice(WINDOW-7,WINDOW-1)
            vals[label+'_loop'] = loops[p][:,far].ravel()
            vals[label+'_closing'] = closing[q][:,edges].ravel()
            vals[label+'_opening'] = opening[q][:,edges].ravel()
        return vals
    y = select(tape['rate'],c,o[1:])
    options = []
    for z in settings:
        means = independent(info,z,j[:WINDOW])
        electric = meter(means,j[:WINDOW],B)
        options.append(select(means,electric,electric))
    scores = {}
    for name,values in y.items():
        forecast = np.array([x[name] for x in options])
        if name.startswith('early') and not np.array_equal(forecast,np.broadcast_to(forecast[0],forecast.shape)):
            raise ArithmeticError('dependence before propagation')
        diff = forecast-forecast[0]
        s = (diff@(values-forecast[0])-.5*np.sum(diff*diff,axis=1))*reader.S
        scores[name] = s.tolist()
    return dict(source=0,sites=sites.tolist(),truth=true,corners=far.tolist(),edges=edges.tolist(),
                scores=scores)


def ranks(records,meters):
    total = np.zeros(1)
    single = []
    for row in records:
        s = np.sum([row['scores'][k] for k in meters],axis=0)
        relative = s-s[row['truth']]
        single.append(int(np.count_nonzero(relative>=-1.e-7)))
        total = (total[:,None]+relative).ravel()
    return dict(per_run=single,upper_rank=int(np.count_nonzero(total>=-1.e-7)),count=len(total))


def summarize(data):
    table = {}
    for block in ['early','late']:
        for name,meters in [('loop',['loop']),('closing',['closing']),('opening',['opening']),
                            ('electric',['closing','opening']),('both',['loop','closing','opening'])]:
            table[block+'_'+name] = ranks(data.values(),[block+'_'+m for m in meters])
    return table


if __name__=='__main__':
    data = {k:evaluate(k) for k in KEYS[4:]}
    results = summarize(data)
    (HERE/'profile_tag.json').write_text(json.dumps(dict(histories=data,results=results),
                                                   indent=2,allow_nan=False)+'\n')
    for k,r in results.items():
        print(k,r['per_run'],r['upper_rank'],r['count'])
