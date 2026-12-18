"""Test all assignments of unknown source rates, keeping the detector panel fixed."""
import json
from math import exp,log
from scipy.special import logsumexp

from .remote_trips import HERE


def panel(run,clock):
    scores = run['tests']['main']['scores']
    truth = run['truth']
    size = len(run['times'])
    if run['valid']!=list(range(1<<size)):
        raise ValueError('a full cube of legal choices is required')
    table = []
    for slow in range(1<<size):
        keep = [value for i,value in enumerate(scores) if (i^truth)&slow==0]
        gain = float(scores[truth]+log(len(keep))-logsumexp(keep))
        sources = [t['home'] for i,t in enumerate(run['times']) if slow>>i&1]
        signs = sum(clock['homes'][str(x)]['slow_margin'] for x in sources)
        table.append(dict(slow=sources,words=len(keep),loop=gain,signs=signs,combined=gain+signs))
    return dict(partitions=table,worst=min(range(len(table)),key=lambda i:table[i]['combined']),
                sphere_min=min(table[0]['loop'],clock['pool']['slow_margin']))


def run():
    loops = json.loads((HERE/'repeated.json').read_bytes())['runs']
    hands = json.loads((HERE/'repeated_clock.json').read_bytes())
    out = {}
    for section in ['stationary','between']:
        parts = {k:panel(r,hands[section]['panels'][k]) for k,r in loops.items()}
        def report(x):
            return dict(log_e=x,tail=exp(-max(0.,x)))
        out[section] = dict(spheres=parts,
            common=report(min(sum(p['partitions'][0]['loop'] for p in parts.values()),
                              hands[section]['pool']['slow_margin'])),
            by_sphere=report(sum(p['sphere_min'] for p in parts.values())),
            by_source=report(sum(p['partitions'][p['worst']]['combined'] for p in parts.values())))
    return out


if __name__=='__main__':
    result = run()
    (HERE/'clock_partition.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    for k,p in result.items():
        print(k,p['common'],p['by_sphere'],p['by_source'])
        for key,s in p['spheres'].items():
            print(key,round(s['partitions'][0]['loop'],3),s['partitions'][s['worst']])
