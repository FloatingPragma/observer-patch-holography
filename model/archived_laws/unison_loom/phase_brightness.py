"""Measured lower counts for the size of a single legal choice's detector response."""
import json
from math import sin

import numpy as np
from scipy.stats import ncx2

from .phase_records import HERE, group

MINIMUM = .1
ALPHA = .025/10


def observed(d, triples, which):
    rows, seen = [], set()
    for index, item in enumerate(triples):
        t, change = item[which]
        corner = item['corner']
        if (t, corner) in seen:
            continue
        seen.add((t, corner))
        # t is the one-based source label. The following measurement is indexed by t.
        a, b = d.triplet[t, corner], d.doublet[t, corner]
        rows.append(dict(triple=index, corner=corner, received=t+1, change=change,
                         channel=[a.real, a.imag, b.real, b.imag]))
    return rows


def bound(rows):
    n = len(rows)
    power = float(np.sum(np.square([r['channel'] for r in rows]))/3)
    response = [2*min(abs(sin(r['change']/18)), abs(sin(r['change']/12))) for r in rows]
    # A small effect caps the available mean magnitude. A large effect can
    # use the full unitary bound. Spend large effects on the tightest caps.
    cap = 13/3
    small = sorted(min(cap, MINIMUM**2/(3*b*b)) for b in response)
    upper = np.array([k*cap+sum(small[k:]) for k in range(n+1)])
    tails = ncx2.sf(power, 4*n, upper)
    if tails[-1] < ALPHA:
        raise ValueError("even the full response model fails")
    k = int(np.argmax(tails >= ALPHA))
    return dict(unique=n, power=power, lower_count=k, prob_zero=float(tails[0]),
                last_rejected=float(tails[k-1]) if k else None,
                first_kept=float(tails[k]))


def run():
    cases = json.loads((HERE/'phase_radius.json').read_bytes())['histories']
    series = group(2)
    result = dict(delta=MINIMUM, alpha=ALPHA)
    for field in ('first', 'last'):
        data = {d.key: observed(d, cases[d.key]['triples'], field) for d in series}
        pooled = [r for v in data.values() for r in v]
        result[field] = dict(rows=data, pooled=bound(pooled),
                             groups={key: bound(v) for key,v in data.items()})
    return result


if __name__ == '__main__':
    doc = run()
    (HERE/'phase_brightness.json').write_text(json.dumps(doc, allow_nan=False)+'\n')
    for side in ('first','last'):
        panel = doc[side]
        print(side, panel['pooled'])
        for key, v in panel['groups'].items():
            print(key, v['unique'], v['lower_count'])
