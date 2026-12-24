"""Which existing reset and seal events could host a two-gap clock comparison?"""
import json
from flint import arb,ctx
import numpy as np

from .law import HERE

DELAYS = (12,22,23,24)
SCALE = 10**8


def available():
    out = {d:[] for d in DELAYS}
    archive = json.loads((HERE/'seal_clock.json').read_bytes())['records']
    for key,r in archive.items():
        for home,start,end,*_ in r['rows']:
            if start==r['writes']:
                out[end-start].append([key,home,start,end])
    return out


def floor(x):
    return int((SCALE*x).floor().unique_fmpz())


def logs(jitter):
    # Each entry encloses -log of the largest allowed probability of
    # agreement at that winding, in units of 1/SCALE.
    with ctx.workprec(140):
        ratio = (3+arb(5).sqrt())/2
        values = []
        for n in range(1,79):
            row = []
            for d in DELAYS:
                angle = arb.pi()*ratio*n*d
                aligned = (angle.cos()**2)
                if jitter:
                    # Absolute deviation in the compensated phase up to .01
                    # radian and independent sign errors <= .001.
                    if abs(angle.sin())<=arb(1)/200:
                        row.append(0)
                        continue
                    aligned = 1-(abs(angle.sin())-arb(1)/200)**2
                    if aligned<arb(1)/2:
                        aligned = (1+998*aligned)/1000
                row.append(floor(-aligned.log()))
            values.append(row)
        return np.array(values,dtype=np.int64),floor(arb(20).log())


def choose(owners,jitter):
    cost,threshold = logs(jitter)
    counts = np.array([len(owners[d]) for d in DELAYS])
    # Enumerate every feasible panel through the first certified size.
    for n in range(1,int(sum(counts))+1):
        choices = np.array([(a,b,j,n-a-b-j) for a in range(min(counts[0],n)+1)
                            for b in range(min(counts[1],n-a)+1)
                            for j in range(min(counts[2],n-a-b)+1)
                            if 0<=n-a-b-j<=counts[3]],dtype=np.int64)
        lo = (choices@cost.T).min(axis=1)
        good = lo>threshold+1
        if not jitter and np.any((~good)&(lo+n>=threshold)):
            raise ValueError('unresolved ideal panel')
        if good.any():
            take = choices[lo.argmax()]
            score = cost@take
            best = int(score.argmin())
            return dict(counts=take.tolist(),size=n,worst=1+best,
                        upper=float(np.exp(-score[best]/SCALE)),
                        zero_lower=float((1-.001-.005**2)**n if jitter else 1.),
                        chosen=[r for d,j in zip(DELAYS,take,strict=True) for r in owners[d][:j]])
    raise ValueError('no qualifying design')


def collect():
    owners = available()
    ratio = (3+np.sqrt(5))/2
    return dict(delays=list(DELAYS),available=[len(owners[d]) for d in DELAYS],
                proposed_plus_78=(np.cos(np.pi*ratio*78*np.array(DELAYS))**2).tolist(),
                ideal=choose(owners,False),tolerance=choose(owners,True))


if __name__=='__main__':
    print(json.dumps(collect(),indent=2,allow_nan=False))
