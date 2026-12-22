"""Read one anonymous table from stdin. Emit the complete surviving set."""
from itertools import product
import json
import sys

from flint import arb, ctx
import numpy as np

from .bounds import (RADIUS, accepted, alphabet, coefficients, cp_outer, early,
                     evaluate, exact_returns, exhaustive)
from .design import DRAWS, NEIGH, PAID, STOPS, check


def predictions(prices):
    clocks = [((arb(5).sqrt()-3)/32-arb(a)/64).exp() for a in prices]
    residual = list(map(arb, prices))
    residual[5] -= 1
    if residual[5] < 0:
        return clocks, None, None
    control = residual[:5] + [sum(residual[5:])/15]*15
    def paid(profile):
        rows = exact_returns(profile, PAID, paid=True)
        return [row[h] for h in range(5, 20) for row in rows]
    return clocks, paid(residual), paid(control)


def validate(table, *, draws=DRAWS):
    check(len(draws) == len(STOPS) and all(type(n) is int and n > 0 for n in draws),
          "invalid exposures")
    check(set(table) == {"homes", "stops", "draws", "counts"}
          and table["homes"] == list(range(5)) and table["stops"] == list(STOPS)
          and table["draws"] == list(draws), "only public settings and counts")
    counts = table["counts"]
    check(len(counts) == 5 and all(len(row) == len(STOPS)
          and all(type(k) is int and 0 <= k <= n for k,n in zip(row, draws))
          for row in counts), "invalid report")
    return counts


def prefixes(lo, hi):
    rates = alphabet()
    def choices(h, j, probs):
        return [i for i, p in enumerate(probs)
                if not (p < float(lo[j,h]) or p > float(hi[j,h]))]
    for face in product(*(choices(h, 0, [(1-x)**2 for x in rates]) for h in range(5))):
        options = [None]*5
        for h, row in enumerate(NEIGH[:5]):
            u,v,w = sorted(row)
            probs = [early(rates[face[h]], rates[face[u]], rates[face[v]], x)
                     for x in rates]
            options[w-5] = choices(h, 1, probs)
        for outer in product(*options):
            yield face+outer


def neutral_check(profile, counts, *, draws=DRAWS):
    for bits in (256, 512, 1024):
        with ctx.workprec(bits):
            probs = exact_returns(profile)
            answers = [accepted(counts[h][j], n, probs[j][h])
                       for j,n in enumerate(draws) for h in range(5)]
            if None not in answers or False in answers:
                break
    return [[h, STOPS[j], a] for (j,h),a in zip(product(range(6), range(5)), answers)
            if a is not True]


def infer(table, *, draws=DRAWS):
    counts = validate(table, draws=draws)
    intervals = np.array([[cp_outer(row[j], n) for row in counts]
                          for j,n in enumerate(draws)])
    lo, hi = intervals[:,:,0], intervals[:,:,1]
    result = dict(prefixes=0, examined=0, compatible=[], unresolved=[])
    with ctx.workprec(256):
        c = coefficients()
        for prefix in prefixes(lo, hi):
            result["prefixes"] += 1
            for batch in exhaustive(prefix):
                result["examined"] += len(batch)
                p = evaluate(batch, c)
                # Compare to widened dyadic endpoints (also exact binary64).
                keep = ((p >= lo-RADIUS) & (p <= hi+RADIUS)).all(axis=(1, 2))
                for profile in batch[keep].tolist():
                    flags = neutral_check(profile, counts, draws=draws)
                    if any(flag is False for _,_,flag in flags):
                        continue
                    if flags:
                        result["unresolved"].append(dict(prices=profile, flags=flags))
                        continue
                    ready, paid, control = predictions(profile)
                    result["compatible"].append(dict(
                        prices=profile, ready=list(map(float, ready)),
                        paid=None if paid is None else list(map(float, paid)),
                        control=None if control is None else list(map(float, control))))
    return result


if __name__ == "__main__":
    print(json.dumps(infer(json.load(sys.stdin)), sort_keys=True))
