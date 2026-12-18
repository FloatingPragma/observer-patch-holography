"""One complete settlement at a time. The original graph enters only for scoring."""
import json

import numpy as np

from .delay_chart import HERE, KEYS, geometry, centre
from .delay_order import axes, construct, splits
from .delay_rank import recover


def single(y,gap):
    """Derive the regular frame and verify the order comparison within this history."""
    u,v,_ = recover(y)
    a,b = axes(v==1)
    lower = splits(y,4,resolved=True)
    if lower['gap']<gap or np.max(y)>44:
        raise ValueError('missing within-sphere separation')
    chart = construct(y,a,b,gap)
    return dict(edges=np.argwhere(np.triu(v==1)).tolist(),units=a.tolist(),
                golden=b.tolist(),lower=lower,chart=chart)


def differences(y,truth):
    h = centre(y)
    edges = h.T@h>0
    return np.argwhere(np.triu(edges!=truth,1)).tolist()


def local(run,rule):
    decisions = np.array([[d[rule] for d in q['loops']] for q in run['questions']])
    bits = np.array([2*q['truth']-1 for q in run['questions']])
    labels = np.where(decisions!=0,abs(decisions),run['writes']+1)
    return labels,dict(n=int(labels.size),miss=int((decisions==0).sum()),
                       wrong=int((decisions*bits[:,None]<0).sum()))


def run():
    data = json.loads((HERE/'delay_readings.json').read_bytes())
    results = {}
    for key,gap in zip(KEYS[4:],[4,3,3,3],strict=True):
        observed,counts = local(data[key],'observed')
        odds,other = local(data[key],'odds')
        witness = single(odds,gap)
        truth = geometry()
        adjacency = truth@truth.T>0
        if differences(odds,adjacency):
            raise ValueError('other timing graph')
        results[key] = dict(odds=other,certificate=witness,primary=counts,
                            primary_differences=differences(observed,adjacency),
                            primary_lower=splits(observed,4,resolved=True))
    return results


if __name__=='__main__':
    data = run()
    (HERE/'delay_single.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    for k,row in data.items():
        d = row['certificate']
        print(k,row['primary_differences'],row['odds'],d['lower']['gap'],
              d['chart']['gap'],d['chart']['comparisons'])
