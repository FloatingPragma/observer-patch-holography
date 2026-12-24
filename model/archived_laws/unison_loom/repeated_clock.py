"""How well do the signs from the actual repeat sources calibrate their clocks?"""
import json
import numpy as np

from . import return_clock, clock_fit as cf
from .remote_trips import HERE
from .contact_cone import bound


def interval(data,theta,g):
    # Common stationary rate in this panel. Bound the score even between grid points.
    cutoff = bound(g,1)
    top = np.log(3)*cutoff/(2*np.pi)
    if not len(data):
        return dict(n=0,plus=0,gap=g,threshold=top,slow_margin=0.,p=1.)
    _,upper = cf.curve(data,cf.GRID)
    near = np.arange(cf.GRID)*cf.DT<=top+cf.DT/2
    # Cover the portion of the cell immediately below 2 pi in the outer set as well.
    ref = cf.score(data,theta)
    margin = float(ref-max(upper[near])-1.e-8)
    fit = cf.fit(data,reference=theta)
    return dict(n=len(data),plus=fit['plus'],gap=g,threshold=top,slow_margin=margin,
                p=float(np.exp(-max(0.,margin))),intervals=fit['outer_radians'],
                vs_zero=ref-cf.score(data,0.))


def run():
    theta = json.loads((HERE/'modular_clock.json').read_bytes())['L1']['best']['phase']
    trials = json.loads((HERE/'repeated.json').read_bytes())['runs']
    raw = {k:return_clock.read(k,theta) for k in trials}
    err = max(check[1] for _,check in raw.values())
    if err>1.e-5:
        raise ValueError('hand mismatch')
    doc = dict(frozen=theta,error=err)
    for label in ['stationary','between']:
        panels = {}
        all_signs = []
        for key,case in trials.items():
            data,_ = raw[key]
            selected = []
            homes = {}
            for r in case['times']:
                use = data['origin']==r['home']
                if label=='between':
                    use &= ((data['write']-data['age']>=r['first'])&(data['write']<=r['later']))
                block = data[use]
                selected.append(block)
                homes[str(r['home'])] = dict(interval(block,theta,r['gap']),
                    readings=[[int(x['write']),int(x['age']),int(x['end']),bool(x['plus'])] for x in block])
            if len(set(homes))!=len(selected):
                raise ValueError('more than one clock per home')
            group = np.concatenate(selected)
            all_signs.append(group)
            panels[key] = dict(homes=homes,pool=interval(group,theta,min(r['gap'] for r in case['times'])))
        joint = interval(np.concatenate(all_signs),theta,min(p['pool']['gap'] for p in panels.values()))
        doc[label] = dict(panels=panels,pool=joint,
            worst_sphere=max(p['pool']['p'] for p in panels.values()),
            worst_home=max(x['p'] for p in panels.values() for x in p['homes'].values()))
    return doc


if __name__=='__main__':
    doc = run()
    (HERE/'repeated_clock.json').write_text(json.dumps(doc,indent=2,allow_nan=False)+'\n')
    print(doc['error'])
    for label in ['stationary','between']:
        print(label,doc[label]['pool'])
        for key,p in doc[label]['panels'].items():
            print(key,p['pool']['n'],round(p['pool']['slow_margin'],3),
                  [round(h['slow_margin'],2) for h in p['homes'].values()])
