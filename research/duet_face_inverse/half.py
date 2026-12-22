"""Certify reduced schedules against the fixed targets, without detector draws."""
from itertools import combinations, product
import json

from flint import arb, ctx
import numpy as np
from scipy.stats import binom

from .bounds import (RADIUS, SUFFIXES, alphabet, coefficients, early, evaluate,
                     exact_returns, exhaustive)
from .design import DEN, DRAWS, STOPS, check
from .separate import archived, exponent, prefix_certificate, prices

UNIT = 2**16
LATE_HALF = DRAWS[:2] + (8*UNIT,)*4
HALF = tuple(n//2 for n in DRAWS)
SHIFT = tuple(u*UNIT for u in (1, 8, 7, 8, 9, 8))
DESIGNS = {"late_half": LATE_HALF, "half": HALF, "shift": SHIFT}


def cdf(p, n, k):
    """Pr[X <= k], including the two outlying cuts used by the quantile."""
    if k < 0:
        return arb(0)
    if k >= n:
        return arb(1)
    return (1-p).beta_lower(n-k, k+1, regularized=True)


def lower_cut(p, n):
    # SciPy proposes an integer. Both sides of the jump must be certified.
    k = int(binom.ppf(1/DEN, n, float(p)))
    check(0 <= k <= n and DEN*cdf(p, n, k-1) < 1 and DEN*cdf(p, n, k) >= 1,
          "uncertified binomial cut")
    return k


def count_range(p, n):
    lo, hi = lower_cut(p, n), n-lower_cut(1-p, n)
    check(lo <= hi, "empty acceptance interval")
    return lo, hi


def intersect(a, b):
    return max(a[0], b[0]), min(a[1], b[1])


def prefix():
    # The original exposures are covered by the original prefix proof.
    prefix_certificate()
    rates = alphabet()
    first = min(exponent((1-x)**2, (1-y)**2, HALF[0])
                for x,y in combinations(rates, 2))
    check(first > arb(DEN).log(), "first stop")
    gaps = []
    for x,u,v in product(rates, repeat=3):
        intervals = [count_range(early(x,u,v,w), HALF[1]) for w in rates]
        for a,b in combinations(intervals, 2):
            lo,hi = intersect(a,b)
            gaps.append(lo-hi)
    check(len(gaps) == 81 and min(gaps) > 0, "second stop")
    return dict(first_min_exponent=str(first), second_pairs=len(gaps),
                second_min_cut_difference=min(gaps))


def returns(profile):
    return [p for row in exact_returns(profile) for p in row[:5]]


def channel(i):
    return STOPS[2+i//5], i%5


def compare(target, rival, draws, ranked, known):
    """One exact empty intersection suffices. For overlap prove all twenty."""
    other = returns(rival)[10:]
    joint = [None]*20
    chance = arb(1)
    for i in ranked:
        stop, home = channel(i)
        n = draws[2+i//5]
        p = target[10+i]
        if (n,i) not in known:
            known[n,i] = count_range(p, n)
        a = known[n,i]
        b = count_range(other[i], n)
        lo,hi = intersect(a,b)
        if lo > hi:
            return dict(rival=rival, stop=stop, home=home, target_range=a,
                        rival_range=b, cut_difference=lo-hi)
        joint[i] = (lo,hi)
        # Exact rectangle probability at the target, assuming independent series.
        chance *= cdf(p,n,hi)-cdf(p,n,lo-1)
    check(all(joint) and chance > 0, "uncertain joint acceptance")
    return dict(rival=rival, shared_counts=[(lo+hi)//2 for lo,hi in joint],
                smallest_width=min(hi-lo+1 for lo,hi in joint),
                probability_at_target=str(chance))


def prefix_counts(target, draws):
    # Identical on both profiles by the distance argument.
    out = []
    for j in range(2):
        for p in target[5*j:5*j+5]:
            lo,hi = count_range(p, draws[j])
            out.append((lo+hi)//2)
    return out


def certify_target(profile):
    truth = returns(profile)
    ref = np.array(list(map(float, truth[10:])))
    c = coefficients()
    threshold = arb(DEN).log()
    known = {}
    schedules = {"equal":HALF, "shift":SHIFT}
    report = {name:dict(affinity=0, disjoint=[], overlaps=[]) for name in schedules}
    for batch in exhaustive(profile[:10]):
        other = batch[np.any(batch != profile, axis=1)]
        q = evaluate(other, c)[:,2:].reshape(-1,20)
        approx = -np.log(np.sqrt(q*ref)+np.sqrt((1-q)*(1-ref)))
        for name, draws in schedules.items():
            n = np.repeat(draws[2:], 5)
            scores = approx*n
            result = report[name]
            for k, i in enumerate(scores.argmax(axis=1).tolist()):
                ball = arb(float(q[k,i]), RADIUS)
                if 0 < ball < 1 and exponent(truth[10+i], ball, int(n[i])) > threshold:
                    result["affinity"] += 1
                    continue
                pair = compare(truth, other[k].tolist(), draws,
                               np.argsort(-scores[k], kind="stable").tolist(), known)
                key = "overlaps" if "shared_counts" in pair else "disjoint"
                result[key].append(pair)
    for result in report.values():
        check(result["affinity"] + len(result["disjoint"]) + len(result["overlaps"])
              == SUFFIXES-1, "incomplete enumeration")
    if any(r["overlaps"] for r in report.values()):
        report["prefix_counts"] = {name: prefix_counts(truth, draws)
                                   for name,draws in (("late_half",LATE_HALF), ("half",HALF))}
    return dict(target=profile, **report)


def certify():
    check(DEN == 57000 and LATE_HALF[2:] == HALF[2:] and SHIFT[:2] == HALF[:2]
          and sum(SHIFT) == sum(HALF) == sum(DRAWS)//2, "exposure contract")
    profiles = {f"opening_{i}":prices(row) for i,row in enumerate(archived())}
    profiles.update(zero=[0]*20, one=[1]*20, two=[2]*20,
                    mixed=np.random.default_rng(1399).integers(3,size=20).tolist())
    with ctx.workprec(256):
        out = dict(draws=DESIGNS, prefix=prefix(), profiles={})
        for name,profile in profiles.items():
            out["profiles"][name] = certify_target(profile)
        return out


if __name__ == "__main__":
    print(json.dumps(certify(), indent=2))
