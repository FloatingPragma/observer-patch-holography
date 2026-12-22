"""Exact simultaneous diamond covers on the delivered active reference orders."""
import json

import numpy as np

from ..unison_dwell import read
from ..unison_tide.order import distances
from .law import BOOKINGS, HERE


def cover(d, g, closed=False):
    if g < 4 or g%4:
        raise ValueError("need four equal bins")
    # All central homes are summed. Every target event has exactly this many covers.
    shifts = [0,g//2,g] if g==4 else [0,g//4,g//2,3*g//4,g]
    coeff = [1,4,1] if g==4 else [1,1,3,1,1]
    def widths(t,span):
        r = min(t,span-t)
        return (d<=r).sum(axis=0) if r>=int(not closed) else np.zeros(len(d),int)
    large = np.stack([widths(t,2*g) for t in range(2*g+1)])
    small = np.stack([sum(c*widths(t-b,g) for b,c in zip(shifts,coeff,strict=True))
                      for t in range(2*g+1)])
    if np.any(large>small):
        j,h = np.argwhere(large>small)[0]
        raise ValueError((g,closed,int(j),int(h)))
    count = large.sum(axis=0)
    half = sum(widths(t,g) for t in range(g+1))
    return dict(offsets=shifts, coefficients=coeff, checked=int(large.size),
                min_slack=int(np.min((small-large)[large>0])),
                max_uniform_ratio=float(np.max(count/half)),
                first_counts=[int(half[0]),int(count[0])],
                last_counts=[int(half[-1]),int(count[-1])])


def certify(info,signs):
    links = info['neighbors']
    d = np.stack([distances(links,i) for i in range(len(links))])
    if not np.array_equal(d,d.T) or not np.all((d<=2).sum(axis=1)==10):
        raise ValueError("unexpected contact graph")
    t = info['passes']
    out = []
    for g in [4,8,12,16,24,32]:
        if t <= 2*g:
            continue
        opened = cover(d,g)
        closed = cover(d,g,True)
        # An actual nonuniform weighting, one atom per active hand read.
        weight = (signs[:2*g+1]!=0).astype(int)
        def counts(offset,span):
            total = 0
            for j in range(1,span):
                total += (d<=min(j,span-j)).sum(axis=0) @ weight[offset+j]
            return int(total)
        whole = counts(0,2*g)
        parts = [counts(k,g) for k in opened['offsets']]
        bound = sum(c*v for c,v in zip(opened['coefficients'],parts,strict=True))
        if whole>bound:
            raise ValueError('failed measured weighting')
        out.append(dict(g=g, starts=t-2*g, open=opened, closed=closed,
                        first_signs=dict(total=whole,parts=parts,bound=bound)))
    return dict(homes=len(d),writes=t,covers=out)


def run():
    result = {}
    for l,seed in BOOKINGS:
        name = f'L{l}-{seed}'
        info,tape,signs,receipts = read.receive(HERE/'records'/name)
        result[name]=dict(sha=receipts[0]['active_sha256'],**certify(info,signs))
    return result


if __name__=='__main__':
    result = run()
    (HERE/'diamonds.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    for k,r in result.items():
        print(k,[(s['g'],s['starts'],s['open']['first_counts']) for s in r['covers']])
