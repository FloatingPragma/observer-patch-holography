"""Independent hand intervals against a duration bound from the observed causal order."""
import json
from math import log,pi
import numpy as np

from . import clock_fit as cf,return_clock,rim_range
from .remote_trips import HERE,KEYS

LOSS = 1+2*log(2)
DIAMETER = 8/3-log(2)
UNIT = log(3)/(2*pi)


def ceiling(p,err):
    if p+err>=1:
        return None
    return LOSS+2*DIAMETER/(1-p-err)


def intervals(panel,start,k):
    out = []
    for d in panel:
        b = d[(d['write']-d['age']>=start)&(d['write']<=start+k)]
        # A trigger at a remote home is timed at the hand origin.
        order = np.lexsort((b['write'],b['origin']))
        a,c = b[order][:-1],b[order][1:]
        if np.any((a['origin']==c['origin'])&(a['write']>c['write']-c['age'])):
            raise ValueError('overlapping exposures')
        out.append(b)
    return out


def constant(d,theta,grid=7200):
    ll,hi = cf.curve(d,grid)
    ref = cf.score(d,theta)
    accepted = hi>=ref-log(20)-1.e-7
    lower = np.maximum(0.,(np.arange(grid)-.5)*2*pi/grid)
    return dict(n=len(d),minimum=float(lower[accepted].min()),
                maximum=float(2*pi if accepted[0] else lower[accepted].max()+2*pi/grid),
                components=int(np.count_nonzero(accepted&~np.roll(accepted,1))),
                ref=ref),lambda bound:float(ref-hi[lower<=bound].max()-1.e-7)


def clip(d,limit,reverse):
    # Exact range of a plus probability over the allowed arc.
    t = d.copy()
    t['plus'] = True
    hi = np.exp(rim_range.phase_cells(t,limit,reverse,1)).ravel()
    t['plus'] = False
    lo = 1-np.exp(rim_range.phase_cells(t,limit,reverse,1)).ravel()
    return lo,hi


def prediction(series,theta,limit,reverse=False,divisor=1,n=64):
    log_score = correction = 0.
    count = 0
    for d in series:
        p = cf.plus(d,d['age']*theta)
        lo,hi = clip(d,limit/divisor,reverse)
        q = np.clip(p,lo,hi)
        count += int(np.count_nonzero(p!=q))
        first,second = p/q,(1-p)/(1-q)
        log_score += np.log(np.where(d['plus'],first,second)).sum()
        if divisor==1:
            continue
        # The expectation of the ratio for a single Bernoulli trial is affine in
        # its true probability. Maximize the product before using any sign values.
        x = d.copy()
        x['plus'] = True
        x['offset'] = second+(first-second)*d['offset']
        x['cross'] = (first-second)*d['cross']
        cells = rim_range.phase_cells(x,limit,reverse,n)
        for i in np.unique(d['origin']):
            rows = cells[d['origin']==i]
            correction += rows.max() if len(rows)==1 else rim_range.allocate(rows)
    return dict(n=count,raw=float(log_score),penalty=float(correction),
                lower=float(log_score-correction-1.e-7))


def run():
    tables = json.loads((HERE/'diamonds.json').read_bytes())
    theta = json.loads((HERE/'modular_clock.json').read_bytes())['L1']['best']['phase']
    full = [return_clock.read(key,theta)[0] for key in KEYS]
    data = intervals(full,1,32)
    panels = dict(all=data,local=[d[d['stay']] for d in data])
    output = dict(theta=theta)
    for tag,series in panels.items():
        stationary,loss = constant(np.concatenate(series),theta)
        scores = {}
        for mode in ['parents','interior','contacts','consent','signs_1']:
            p = max(tables[key][mode]['32']['summary']['pairs']['high'] for key in KEYS)
            cases = dict(largest=p)
            for error in [0,.1,.25]:
                t = ceiling(p,error)
                if t is None:
                    continue
                phase = UNIT*t
                entry = dict(time=t,phase=phase,constant=loss(phase/32))
                if mode=='parents':
                    entry['bets'] = {name:[prediction(series,theta,phase,rev,div) for div in (1,2,4)]
                                     for name,rev in [('positive',False),('either',True)]}
                    entry.update(free=rim_range.score(series,theta,phase),
                                 reverse=rim_range.score(series,theta,phase,True),
                                 settlements=[rim_range.score([d],theta,phase)['joint'] for d in series])
                cases[str(error)] = entry
            scores[mode] = cases
        output[tag] = dict(calibration=stationary,tests=scores)
    return output


if __name__=='__main__':
    data = run()
    (HERE/'diamond_clock.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    for tag in ['all','local']:
        x = data[tag]
        print(tag,x['calibration'])
        for key,d in x['tests'].items():
            print(key,d['largest'],[(k,round(v['time'],4),round(v['constant'],4),
                                    round(v.get('free',{}).get('joint',0),3),
                                    round(v.get('reverse',{}).get('joint',0),3))
                                  for k,v in d.items() if k!='largest'])
