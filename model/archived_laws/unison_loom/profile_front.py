"""Rank the five-bit message strictly before the fitted arrivals."""
import json
from types import SimpleNamespace

import numpy as np
from scipy.special import erf, erfinv

from .profile_joint import fractions, delays
from .profile_readings import HERE, KEYS, WINDOW, packet, assignments, reader
from .field_tag import predict
from .profile_tag import ranks


def masks(info,B,models):
    cos,hops,part = assignments(info,B)
    coord = SimpleNamespace(cos=cos,hops=hops)
    out = {}
    for name,row in models.items():
        d = fractions(coord,row['kind'],row['wide'])
        tau = delays(d,row['g'],row['T'])-row['extra']
        y = np.arange(WINDOW)[:,None]
        # Require both endpoints ahead of the signal for a shared electric meter.
        corners = (y+1.e-8<tau[part[0]]) & (hops[part[0]]>=2)
        # The pair probes one electric value. In the stricter comparison
        # require the next opening itself to precede the front at both ends.
        pair = corners[1:] if row.get('received') else corners[:-1]
        seams = (pair.astype(int)@(B.T!=0))==2
        out[name] = (corners,seams)
    return out


def inspect(key,models,control):
    info,tape,_,j,o,c,_,B = packet(key)
    sets = masks(info,B,models)
    sites = np.array(control['sites'])
    assert np.array_equal(sites,np.flatnonzero(B[:,0]))
    z = (tape['lo'][0]-tape['hi'][0])/np.sqrt(12)
    u = erf(abs(z[sites])/np.sqrt(2))
    bits = (u>=.5).astype(int)
    # Form bins with the same normal CDF used in the declared disclosure.
    from scipy.special import ndtr
    exact = 2*ndtr(abs(z[sites]))-1
    if np.max(abs(u-exact))>1.e-12:
        raise ValueError('wrong setting')
    residual = np.ldexp(np.floor(np.ldexp(exact-.5*bits,40))+.5,-40)
    mesh = reader.layout(info)
    lo,el = [],[]
    for index in range(32):
        x = z.copy()
        x[sites] = np.sign(z[sites])*np.sqrt(2)*erfinv(residual+.5*((index>>np.arange(5))&1))
        mean = predict(mesh,x,j[:WINDOW])
        loops = (.4*mean[:,:,1]-.6*mean[:,:,3])
        closing = np.cumsum(j[:WINDOW]-reader.H*(loops@B.T),axis=0)
        lo.append(mean)
        el.append(closing)
    lo,el = np.array(lo),np.array(el)
    def score(y,pred):
        v = (-1/6)*np.sum((y-pred)**2,axis=tuple(range(1,pred.ndim)))
        return v-v[0]
    # Independently reproduce the outlying class comparison.
    far,edges = control['corners'],control['edges']
    for name,y,p in [('loop',tape['rate'][:44,far],lo[:,:,far]),
                     ('closing',c[:43,edges],el[:,:43,edges]),('opening',o[1:44,edges],el[:,:43,edges])]:
        np.testing.assert_allclose(score(y[-6:],p[:,-6:]),control['scores']['late_'+name],atol=1.e-4)
    truth = int(bits@(1<<np.arange(5)))
    reports = {}
    for name,(corners,seams) in sets.items():
        x,y = lo[:,corners],el[:,:-1][:,seams]
        s = score(tape['rate'][:WINDOW][corners],x)
        energy = score(c[:WINDOW-1][seams],y)+score(o[1:WINDOW][seams],y)
        spread = float((np.sum(np.var(x,axis=0))+2*np.sum(np.var(y,axis=0)))/6)
        reports[name] = dict(truth=truth,scores=dict(loop=s.tolist(),electric=energy.tolist()),
                             corners=int(corners.sum()),seams=int(seams.sum()),spread=spread)
    return reports


def run():
    variants = json.loads((HERE/'profile_width.json').read_bytes())
    choices = {label:d['ball_grow'] for label,d in variants.items()}
    choices.update({k:variants['point'][k] for k in ['ball_steady','arc_steady','hop_steady']})
    static = json.loads((HERE/'profile_static.json').read_bytes())['comparisons']
    for label,pane in static.items():
        for k in ['ball','graph','angular_modes','arc']:
            entry = pane[k]
            choices[label+'_'+k] = dict(kind=entry['kind'],g=0.,T=entry['front'],
                wide=choices[label]['wide'],extra=choices[label]['extra'])
    choices.update({'received_'+k:dict(row,received=True) for k,row in choices.items()})
    control = json.loads((HERE/'profile_tag.json').read_bytes())['histories']
    data = {key:inspect(key,choices,control[key]) for key in KEYS[6:]}
    results = {}
    for name in choices:
        panel = [rows[name] for rows in data.values()]
        results[name] = dict(loop=ranks(panel,['loop']),electric=ranks(panel,['electric']),
                             both=ranks(panel,['loop','electric']),spread=sum(x['spread'] for x in panel))
    return dict(models=choices,held=data,results=results)


if __name__=='__main__':
    doc = run()
    (HERE/'profile_front.json').write_text(json.dumps(doc,indent=2,allow_nan=False)+'\n')
    for k,t in doc['results'].items():
        print(k,t['loop']['upper_rank'],t['electric']['upper_rank'],t['both']['upper_rank'],t['spread'])
