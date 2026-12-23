"""Check lower-cost exclusions for the exact reader with a finite family of pairs."""
from itertools import combinations, product
import json

from flint import arb, ctx
import numpy as np

from .design import A, DEN, STOPS, check
from .envelope import decode
from .half import UNIT, cdf, count_range, intersect, returns
from .native import ex
from .reader import infer
from .separate import prices

# Prefix, target suffix, public rival suffix, componentwise upper exposure limits.
OPTIMUM = (1,8,1,8,13,6)
BOXES = [
    (3189, 57466, 57361, (52,35,11,11)),
    (52093, 3222, 3951, (27,7,25,23)),
    (14128, 1825, 1717, (17,18,19,4)),
    (8356, 18013, 18048, (11,15,7,17)),
    (16396, 11431, 11539, (6,11,14,5)),
    (6160, 14449, 14865, (2,8,2,25)),
    (4705, 23026, 23049, (3,9,12,7)),
]
PROPOSAL = (1,8,6,8,10,8)


def realize(profile):
    """Exhibit legal choices, then let the native opening do the actual work."""
    edges = [(i,j) for i,j in combinations(range(20),2)
             if A[i,j] and profile[i] == 1 and profile[j] == 2 and i != 5]
    chosen = next(m for m in combinations(edges,4) if len(set(sum(m,()))) == 8)
    recipients = [h for h in range(20) if h != 5 and profile[h] == 1
                  and h not in sum(chosen,())]
    check(len(recipients) == 4 and profile[5] == 1, "invalid target")
    rng = np.random.default_rng(1399007)

    class OpeningChoices:
        def permutation(self, pairs):
            rest = [tuple(row) for row in pairs.tolist() if tuple(row) not in chosen]
            check(len(rest)+4 == len(pairs), "non-native matching")
            return np.array([*chosen,*rest])

        def choice(self, a, *args, **kwargs):
            if args == (4,) and kwargs == {"replace":False}:
                check(set(recipients) <= set(a), "non-native recipients")
                return np.array(recipients)
            return rng.choice(a, *args, **kwargs)

        def __getattr__(self, attr):
            return getattr(rng, attr)

    sim, record = ex.prepare(OpeningChoices())
    ex.seal(sim)
    check(prices(record) == profile, "opening realization")
    return dict(edges=chosen, recipients=recipients)


def overlap_lower(p, q, n):
    """Lower bound on the minimum sum of the two testing errors at n trials."""
    rho = (p*q).sqrt()+((1-p)*(1-q)).sqrt()
    cheap = rho**(2*n)/2
    if cheap*DEN > 2:
        return cheap
    if q < p:
        p,q = q,p
    check(p < q, "uncertain ordering")
    # log(P_q[k]/P_p[k]) increases through zero between k and k+1.
    left = ((1-p)/(1-q)).log()
    slope = left+(q/p).log()
    k = int(float(n*left/slope))
    check(0 <= k < n and k*slope <= n*left < (k+1)*slope, "likelihood crossing")
    return cdf(q,n,k)+cdf(1-p,n,n-k-1)


def box_witness(entry):
    prefix, i, j, box = entry
    a,b = [decode(prefix)+decode(s) for s in (i,j)]
    u,v = returns(a),returns(b)
    margins = []
    for s,limit in enumerate(box, 2):
        ratios = [overlap_lower(u[h],v[h],UNIT*limit)*DEN/2
                  for h in range(5*s,5*s+5)]
        check(all(r > 1 for r in ratios), "box not excluded")
        margins.append(min(int((r.lower()*1000).floor().unique_fmpz()) for r in ratios))
    return dict(target=a, rival=b, choices=realize(a), upper=box,
                min_error_ratio_floor_milli=margins)


def check_budgets(boxes):
    # Cover the union of both cost sublevel sets, including ties.
    last = OPTIMUM[2:]
    launches = sum(last)
    exchanges = sum(x*y for x,y in zip(last, STOPS[2:], strict=True))
    total = 0
    uncovered = []
    for a,b,c in product(range(1,max(launches,exchanges//4)+1), repeat=3):
        d = max(launches-a-b-c, (exchanges-4*a-6*b-9*c)//11)
        if d < 1:
            continue
        upper = max((w for x,y,z,w in boxes if a<=x and b<=y and c<=z), default=0)
        uncovered.extend((a,b,c,k) for k in range(upper+1,d+1))
        total += d
    check(uncovered == [last], f"budget coverage mismatch {uncovered[:4]}")
    return total-1


def common_table(a,b,units):
    n = tuple(x*UNIT for x in units)
    u,v = returns(a),returns(b)
    shared = []
    probability = arb(1)
    for p,q,m in zip(u,v,np.repeat(n,5).tolist(),strict=True):
        lo,hi = intersect(count_range(p,m),count_range(q,m))
        check(lo <= hi, "no common count")
        shared.append((lo+hi)//2)
        probability *= cdf(p,m,hi)-cdf(p,m,lo-1)
    table = dict(stops=list(STOPS), homes=list(range(5)), draws=list(n),
                 counts=np.array(shared).reshape(6,5).T.tolist())
    result = infer(table, draws=n)
    kept = [v["prices"] for v in result["compatible"]]
    check(not result["unresolved"] and a in kept and b in kept, "reader rejected pair")
    return dict(table=table, survivors=kept, probability_at_target=str(probability))


def verify():
    with ctx.workprec(256):
        boxes = [box_witness(row) for row in BOXES]
        cheaper = check_budgets([row["upper"] for row in boxes])
        example = common_table(boxes[0]["target"],boxes[0]["rival"],PROPOSAL)
        return dict(boxes=boxes, excluded_allocations=cheaper, proposal_example=example)


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
