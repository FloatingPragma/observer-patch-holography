"""An equiprobable bit encoded across every opening direction."""

from bisect import bisect_left
from collections import Counter
from hashlib import sha256
import json
from math import atanh, comb, expm1, fsum, log, log1p, sqrt
from multiprocessing import Pool
import sys

from . import trial
from .. import order, reader

OPPOSITE = reader.turn.network.opp


def challenge(book, n):
    """The keeper withholds a single sign and all earlier pages."""
    starts = {h: tuple(map(reader.turn.signed, word[1:]))
              for _, _, added in book for h, word in added}
    p = starts[0][0]
    bit = 1 if p < OPPOSITE[p] else -1
    normalized = [tuple(x if bit == 1 else OPPOSITE[x] for x in starts[h]) for h in range(n)]
    return bit, normalized


def odds(t):
    # Half log odds, divided by t so very late scores retain precision.
    return (atanh(t)/t if t < 1 else None), atanh(t/sqrt(5))/t


def decide(i, j, t):
    """i and j are signed excesses among aligned and oblique readings."""
    if t == 1 and i:
        return 1 if i > 0 else -1
    if not i and not j:
        return 0
    a, b = odds(t)
    value = (a or 0)*i+b*j
    if abs(value) < 1e-10:
        raise ArithmeticError("Unresolved comparison")
    return 1 if value > 0 else -1


def predict(launch, paths, answers, edges):
    """Only routes before this entry, plus this entry's first replies."""
    legs = reader.cross(launch, edges)
    for routes in paths:
        sent = [tuple(row[(k+delta) % 3] for k in range(3))
                for row, delta in zip(legs, routes, strict=True)]
        legs = reader.cross(sent, edges)
    i = j = 0
    for inputs, heard in zip(legs, answers, strict=True):
        for p, q in zip(inputs, heard, strict=True):
            if q in (p, OPPOSITE[p]):
                i += 1 if p == q else -1
            else:
                j += reader.turn.network.side(p, q)
    return decide(i, j, 9.0**(-len(paths)))


def evaluate(data):
    books = data["books"]
    hidden, proposal = challenge(books[0], len(books))
    edges = reader.wiring(data["near"])
    paths = []
    for r in range(1, len(books[0])-1):
        fresh = [tuple(map(reader.turn.signed, b[r][0][1::2])) for b in books]
        guess = predict(proposal, paths, fresh, edges)
        yield hidden*guess
        paths.append(tuple(b[r][0][0] for b in books))


def binomial(n, p):
    return [comb(n, i)*p**i*(1-p)**(n-i) for i in range(n+1)]


def optimum(m, r):
    """Exact finite sum for the two opposite preparations, evaluated numerically."""
    t = 9.0**(1-r)
    a, b = odds(t)
    terms = []
    for k, weights in enumerate(binomial(m, 1/6)):
        if t == 1 and k:
            terms.append(weights)
            continue
        choices = binomial(m-k, (1+t/sqrt(5))/2)
        offsets = [(2*j-(m-k))*b for j in range(len(choices))]
        for i, chance in enumerate(binomial(k, (1+t)/2)):
            cut = -(2*i-k)*(a or 0)
            start = bisect_left(offsets, cut)
            tie = choices[start] if start < len(offsets) and offsets[start] == cut else 0
            terms.append(weights*chance*(fsum(choices[start:])-tie/2))
    return fsum(terms)


def limits(m, r):
    """Return full-path capacity in bits and a bound on total variation."""
    t = 9.0**(1-r)
    # Even series for the divergence, avoiding subtraction of nearly equal logs.
    def cost(u):
        if u == 1:
            return log(2)
        return fsum(u**k/(2*k*(2*k-1)) for k in range(1, 21))
    u = t*t
    capacity = m*(cost(u)+5*cost(u/5))/(6*log(2))
    loss = u/6*(1/(1+sqrt(1-u))+1/(1+sqrt(1-u/5)))
    tv = sqrt(-expm1(2*m*log1p(-loss)))
    return capacity, tv


def replay(kernel, pool, row):
    first = row["first"]
    digest = sha256()
    results = [Counter() for _ in range((5, 11)[row["level"]])]
    args = [(seed, None) for seed in range(first, first+row["count"])]
    for line, data in order.verified(kernel, "routed", args, pool, row["level"]):
        digest.update(line)
        for tally, result in zip(results, evaluate(data), strict=True):
            tally[result] += 1
    if digest.hexdigest() != row["digest"]:
        raise ValueError("Different release")
    return dict(level=row["level"], digest=row["digest"],
                counts=[[c[1], c[0], c[-1]] for c in results])


if __name__ == "__main__":
    if sys.argv[1] == "--report":
        for row in json.loads((trial.HERE / "memory.json").read_text()):
            m = (60, 240)[row["level"]]
            for r, counts in enumerate(row["counts"], 1):
                observed = (counts[0]+counts[1]/2)/sum(counts)
                print(m, r, counts, round(observed, 6), round(optimum(m, r), 6), *limits(m, r))
        for r in (65, 66, 70, 72):
            print("extension", r, *limits(60*4**202, r))
    else:
        source = json.loads((trial.HERE / "results.json").read_text())
        with Pool(8) as pool:
            result = [replay(sys.argv[1], pool, r) for r in source if r["rule"] == "routed"]
        print(json.dumps(result, separators=(",", ":")))
