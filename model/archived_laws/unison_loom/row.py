"""Three independent variations of the same C,A,B,D information register."""
import json

import numpy as np
from scipy.stats import chi2

from ..chime import sphere
from ..unison_weave.continuity import endpoints
from ..unison_weave.gate import rows, outside, JOINT
from ..unison_dwell.read import receive
from .cut import measurement
from .balance import ALPHA, S
from .law import HERE, BOOKINGS

# Exchange C with A, B with D, then the two inner seats with the two outer.
CONTRAST = np.array([[1.,-1,0,0], [0,0,1,-1], [.5,.5,-.5,-.5]])
TARGET = np.array([0.,0.,1.])


def read(info, tape):
    j, b = measurement(info, tape)
    slots, _ = endpoints(info)
    panel = list(rows(info["partners"]))
    start = np.array(info["initial_loads"])
    words = sphere._codes(info).reshape(len(start),info['passes'],3)
    n = np.zeros(4, int)
    seen, frozen = np.zeros((2,4))
    cov = np.zeros((4,4))
    for t in range(info['passes']):
        w = np.zeros((4,j.shape[1]))
        for c,a,v,d in panel:
            if start[c]!=1 or start[d]!=1 or (start[a]==1)==(start[v]==1):
                continue
            left = outside(words[c,t,0])
            right = outside(words[d,t,0])
            seat = JOINT[left,right]
            edge = slots[a,0]
            if w[:,edge].any():
                raise ValueError('duplicate observation')
            charge = int(start[a])+int(start[v])-2
            n[seat] += 1
            w[seat,edge] = charge
            frozen[seat] += int(start[a]!=1)
            seen[seat] += int(start[a]!=1)+charge*j[t,edge]
        # Correlated noise of observations using the same two-loop meter.
        g = w@b
        cov += (2*w@w.T+ALPHA*g@g.T)/S
        start = words[:,t,2]//3 % 3
    return n, seen, frozen, cov


def pool(panels):
    n, seen, frozen, cov = [sum(v) for v in zip(*panels,strict=True)]
    if np.any(n<=0):
        raise ValueError('empty seat')
    weights = CONTRAST/n
    response = weights@seen
    unchanged = weights@frozen
    uncertainty = weights@cov@weights.T
    def distance(diff):
        q = float(diff@np.linalg.solve(uncertainty,diff))
        return dict(chi2=q, tail=chi2.sf(q,3))
    return dict(counts=n.tolist(), per_seat=(seen/n).tolist(),
                contrast_bits=response.tolist(), frozen_bits=unchanged.tolist(),
                covariance=uncertainty.tolist(), se=np.sqrt(np.diag(uncertainty)).tolist(),
                nominal=distance(response-TARGET), frozen=distance(response-unchanged),
                constant=distance(response), flip=distance(response-CONTRAST[:,0]*2),
                outer_move=int(n[0]), inner_move=int(n[3]))


def run():
    out = {}
    for l in (1,2):
        table = {}
        for level,seed in BOOKINGS:
            if l==level:
                k=f'L{level}-{seed}'
                info,tape,_,_=receive(HERE/'records'/k)
                table[k]=info['passes'],read(info,tape)
        drop = max(table,key=lambda k:table[k][0])
        out[str(l)] = dict(total=pool([v for _,v in table.values()]), omit=drop,
                           shorter=pool([v for k,(_,v) in table.items() if k!=drop]))
    return out


if __name__=='__main__':
    r = run()
    (HERE/'row.json').write_text(json.dumps(r, indent=2, allow_nan=False)+'\n')
    for k in ('1','2'):
        for label in ('total','shorter'):
            v = r[k][label]
            print(k,label,np.round(v['contrast_bits'],3),np.round(v['se'],3),
                  [round(v[key]['chi2'],3) for key in ('nominal','frozen','constant','flip')])
