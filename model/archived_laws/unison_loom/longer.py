"""Repeat the frozen reveal orders through 80 or the earlier common validated endpoint."""
import json

import numpy as np

from . import nested
from .remote_trips import HERE, KEYS


def extended():
    data = json.loads((HERE/'shutter.json').read_bytes())
    frozen = json.loads((HERE/'nested.json').read_bytes())
    out = {}
    for key,case in data.items():
        pred,raw = nested.forecast(key,case,end=80)
        other,_ = nested.forecast(key,case,True,end=80)
        start = max(t['late'] for t in case['rows'])+1
        err = np.max(abs(pred-other),axis=(0,2,3))
        n = int(np.flatnonzero(np.r_[err>=1.e-5,True])[0])
        if n<min(60-start,len(raw)):
            raise ValueError('too short for the original test')
        result = dict(last=n+start,error=float(max(err[:n])))
        for label,m in nested.masks(case,raw.shape[1]):
            order = tuple(x['bit'] for x in frozen['runs'][key][label]['steps'])
            result[label] = nested.score(pred[:,:n],raw[:n],m,case['truth'],fixed=order)
            alternate = nested.score(other[:,:n],raw[:n],m,case['truth'],fixed=order)
            for k in ['log_e','average']:
                if abs(result[label][k]-alternate[k])>0.001:
                    raise ValueError('inconsistent scores')
        out[key] = result
    return dict(runs=out,total=nested.summarize(out,frozen['total'].keys()))


if __name__=='__main__':
    doc = extended()
    (HERE/'longer.json').write_text(json.dumps(doc,indent=2,allow_nan=False)+'\n')
    print([r['last'] for r in doc['runs'].values()])
    print(doc['total'])
