"""Test the speed inferred on two global bands against local records."""
import json

import numpy as np
from scipy.special import logsumexp

from . import field_tag as ft
from .law import HERE, BOOKINGS
from .reader import H, S, layout
from .relativity import current
from .score import WINDOW

PANELS = {'point': (1.,0.,0), 'wide': (1.,1.,1),
          'half': (.5,0.,0), 'double': (2.,0.,0)}


def outside(d,writes,speed,level,scale,margin,extra):
    lower = np.sqrt(3)/2*d
    lag = np.arange(writes)[:,None]
    return lower > margin+H*speed*scale*2**level*(lag+extra)+1.e-12


def test_word(y,means,select):
    ref = means[0,select]
    diff = means[:,select]-ref
    diff -= diff.mean(axis=0)
    r = y[select]-means[:,select].mean(axis=0)
    delta = S*np.sum(diff*(r-.5*diff),axis=(1,2))
    spread = S/2*np.sum(diff*diff)/len(means)
    return dict(n=int(select.sum()),spread=float(spread),
                log_weights=(delta-logsumexp(delta)).tolist())


def trial(key,speed):
    info,tape,_,receipt = ft.receive(HERE/'records'/key)
    if receipt != json.loads((HERE/'manifest.json').read_bytes())[key]['receipts']:
        raise ValueError('wrong delivery')
    mesh = layout(info)
    z = np.sqrt(S)*(tape['lo'][0]-tape['hi'][0])/2
    candidates,truth = ft.mask(z,ft.endpoints(info)[0][0])
    flux = current(info,mesh)
    means = np.stack([ft.predict(mesh,row,flux) for row in candidates])
    dist = ft.distances(info)
    tests = {}
    for name,args in PANELS.items():
        mask = outside(dist,len(flux),speed,info['level'],*args)
        tests[name] = test_word(tape['rate'][:WINDOW],means,mask)
    return dict(truth=truth,speed=float(speed),tests=tests)


def run():
    facets = json.loads((HERE/'facets.json').read_bytes())['5']['groups']
    book = {f'L{l}-{s}':trial(f'L{l}-{s}',np.sqrt(facets[f'L{l}']['speed2']))
            for l,s in BOOKINGS}
    result = dict(trials=book)
    omit = json.loads((HERE/'field_tag.json').read_bytes())['omit']
    for name in ['L1','L2','shorter']:
        data = [r for key,r in book.items() if key.startswith(name) or
                (name=='shorter' and key[:2]=='L2' and key!=omit)]
        block = {}
        for test in PANELS:
            rows = [t['tests'][test] for t in data]
            scores = ft.randomization(np.array([r['log_weights'] for r in rows]),
                                      [t['truth'] for t in data])
            block[test] = dict(n=sum(r['n'] for r in rows),
                               spread=sum(r['spread'] for r in rows),**scores)
        result[name] = block
    return result


if __name__=='__main__':
    report = run()
    (HERE/'cone.json').write_text(json.dumps(report,allow_nan=False,indent=2)+'\n')
    for panel in ['L1','L2','shorter']:
        for code,row in report[panel].items():
            print(panel,code,row['n'],row['spread'],row['correct'],row['p'])
