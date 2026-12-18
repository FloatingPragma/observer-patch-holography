"""What do second-shell hand triggers add to the local Loom source reading?"""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
import json

import numpy as np

from . import polarity_region
from .cutoff_paths import archive
from .latency import packet
from .law import BOOKINGS


def support(region, h):
    """Keep the contact outcomes needed for the trigger without conditioning on them."""
    near = region.near[h]
    shell = np.flatnonzero((near @ region.near) & ~near)
    _, edges, law = region.possible(h, include_second_shell=True)
    incidence = region.d.C[edges][:,region.faces[h]].astype(int)
    rings = incidence.any(axis=1)
    pairs = region.d.mesh.pair[edges]
    loc = (shell[:,None,None] == pairs[None]).any(axis=2)
    if not np.all(loc.sum(axis=1) == 3):
        raise ValueError('incomplete trigger')
    ring_edges = np.asarray(edges)[rings]
    joint = Counter()
    for v, w in law.items():
        x = np.asarray(v)
        flags = tuple((loc @ abs(x)) > 0)
        joint[flags, tuple(map(int, x[rings]))] += w
    return shell, ring_edges, incidence[rings], joint


def collapse(joint, incidence, *, flags=False, circulation=False):
    """Exact posterior counts by disclosed instrument."""
    groups = defaultdict(Counter)
    for (mask, v),w in joint.items():
        tag = (mask if flags else (), tuple(v @ incidence) if circulation else ())
        groups[tag][v] += w
    return groups


def spread(groups):
    """Expected sum of conditional variances in source units."""
    total = sum(sum(g.values()) for g in groups.values())
    result = Fraction()
    for group in groups.values():
        if len(group) < 2:
            continue
        n = sum(group.values())
        energy = sum(w*sum(x*x for x in v) for v,w in group.items())
        square = sum(sum(x*w for x,w in zip(col,group.values()))**2 for col in zip(*group))
        result += Fraction(n*energy-square, 12*n*total)
    return result


def queries(group):
    """A smallest fixed subset of signed ring readings separating every possible vector."""
    choices = list(group)
    variable = [i for i, col in enumerate(zip(*choices)) if len(set(col)) > 1]
    for k in range(len(variable)+1):
        for take in combinations(variable, k):
            if len({tuple(v[i] for i in take) for v in choices}) == len(choices):
                return take
    raise ArithmeticError('incomplete support')


def recover(group, observed, take):
    matches = [v for v in group if all(v[i] == observed[i] for i in take)]
    if len(matches) != 1:
        raise ValueError('insufficient or inconsistent later disclosure')
    return matches[0]


def mean(group):
    total = sum(group.values())
    return np.array([w/total for w in group.values()]) @ np.asarray(list(group))


def listener(region, h, triggers):
    shell, edges, c, joint = support(region,h)
    prior = collapse(joint,c)[(),()]
    groups = collapse(joint,c,flags=True)
    mask = tuple(triggers[shell])
    after = groups[mask,()]
    if not after:
        raise ValueError('incompatible trigger mask')
    # Freeze all queries from the flag panel before inspecting any signed reply.
    take = queries(after)
    selected = edges[list(take)]
    observed = dict(zip(take, region.d.gains[region.index,selected].astype(int), strict=True))
    predicted = recover(after, observed, take)
    actual = tuple(map(int, region.d.gains[region.index,edges]))
    if actual != predicted:
        raise AssertionError('withheld gains')
    n = tuple(actual @ c)
    alone = collapse(joint,c,circulation=True)
    both = collapse(joint,c,flags=True,circulation=True)
    cases = {}
    for kind, panels, key in [('prior',{0:prior},0), ('mask',groups,(mask,())),
                              ('loops',alone,((),n)), ('both',both,(mask,n))]:
        cases[kind] = dict(spread=spread(panels), alternatives=len(panels[key]))
    return dict(cases=cases, edges=edges, prior=mean(prior), shifted=mean(after),
                truth=np.array(predicted), shell=shell.tolist(), flags=list(map(int,mask)),
                query=selected.tolist(), replies=list(map(int, observed.values())))


def settlement(key):
    R = polarity_region.Region(key)
    signs, _, _ = archive(key)
    _, _, _, _, o, c, z, B = packet(key)
    estimate = (o[2]+c[1]-o[1]-c[0])/2+B@z[1]/3
    W = np.zeros(len(B))
    expected = Counter()
    ambiguous = Counter()
    asks = Counter()
    examples = []
    baseline = 0.
    count = 0
    for h in range(R.d.mesh.n):
        if not R.admission(h):
            continue
        count += 1
        data = listener(R,h,signs[1] != 0)
        edges = data['edges']
        weights = (data['shifted']-data['prior'])/12
        W[edges] += weights
        baseline += weights@data['prior']
        asks[len(data['query'])] += 1
        for label, case in data['cases'].items():
            expected[label] += case['spread']
            ambiguous[label] += int(case['alternatives'] > 1)
        if ((key == 'L2-6093' and h == 4) or
                (data['cases']['both']['alternatives'] > 1 and not examples)):
            examples.append(dict(home=h, shell=data['shell'], flags=data['flags'],
                                 query=data['query'], replies=data['replies'],
                                 support={k:v['alternatives'] for k,v in data['cases'].items()}))
    return dict(homes=count, expected={k:float(v) for k,v in expected.items()},
                ambiguous=dict(ambiguous), queries=dict(sorted(asks.items())), examples=examples,
                electric=float(W@estimate-baseline), realized=float(W@R.d.gains[1]-baseline),
                variance=float(3*(W@W)+39/225*np.sum((W@B)**2)))


def run():
    return {f'L{l}-{s}':settlement(f'L{l}-{s}') for l,s in BOOKINGS}


if __name__ == '__main__':
    print(json.dumps(run(), indent=2, allow_nan=False))
