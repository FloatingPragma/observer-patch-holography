"""Outcome-free comparison against all fixed-prefix alternatives."""
import gzip
from hashlib import sha256
from itertools import combinations, product
import json

from flint import arb, ctx
import numpy as np

from model.candidate_laws.duet.experiments.duet_cycle.face import execute, recover
from .design import DEN, DRAWS, NEIGH, STOPS, check
from .bounds import (RADIUS, SUFFIXES, alphabet, coefficients, early, evaluate,
                     exact_returns, exhaustive)

ARCHIVE_HASH = "b26e5ed3ffb15c30e48ecaea99f481479eba7cd9df6371c5962ba6588057e688"


def archived():
    raw = gzip.decompress(execute.ARCHIVE.read_bytes())
    check(sha256(raw).hexdigest() == ARCHIVE_HASH, "historical archive")
    return json.loads(raw)


def prices(record):
    a = [0]*20
    a[5] = 1
    for i, j, _ in record["edges"]:
        a[i] += 2
        a[j] += 2
    for i, j, _ in record["moves"]:
        a[i] -= 1
        a[j] += 1
    return a


def exponent(p, q, n):
    return -n*((p*q).sqrt()+((1-p)*(1-q)).sqrt()).log()


def prefix_certificate():
    rates = alphabet()
    for i, x in enumerate(rates):
        s = execute.Cycle(np.ones(20, int))
        s.reserve2.fill(6+i)
        s.energy2 = s.total()
        s.debit(0, 0)
        check(abs(3*s.directions()[0, 0]**2-float(x)) < 1e-14
              and abs(recover.SQ[i]-float(x)) < 1e-14, "executable alphabet")
    outside = [[int(j) for j in row if j >= 5] for row in NEIGH[:5]]
    check(sorted(outside) == [[i] for i in range(5, 10)], "first matching")
    first = [exponent((1-p)**2, (1-q)**2, DRAWS[0]) for p,q in combinations(rates, 2)]
    second = [exponent(early(x,u,v,p), early(x,u,v,q), DRAWS[1])
              for x,u,v in product(rates, repeat=3) for p,q in combinations(rates, 2)]
    check(all(e > arb(DEN).log() for e in first+second), "prefix separation")
    return dict(outside=outside, comparisons=[len(first), len(second)],
                minima=[str(min(first)), str(min(second))])


def screen(target):
    c = coefficients()
    ref = evaluate(np.array([target]), c)[0, 2:].ravel()
    truth = [v for row in exact_returns(target)[2:] for v in row[:5]]
    check(all(abs(p-float(x)) < RADIUS for p, x in zip(truth, ref)), "target enclosure")
    cutoff = arb(DEN).log()
    worst = np.inf
    minimum = arb(10**9)
    unresolved = []
    count = 0
    for batch in exhaustive(target[:10]):
        other = batch[np.any(batch != target, axis=1)]
        q = evaluate(other, c)[:, 2:].reshape(-1, 20)
        scores = -np.log(np.sqrt(q*ref)+np.sqrt((1-q)*(1-ref)))*DRAWS[2]
        channels = scores.argmax(axis=1)
        worst = min(worst, float(scores.max(axis=1).min()))
        for i, channel in enumerate(channels):
            count += 1
            channel = int(channel)
            p = truth[channel]
            ball = arb(float(q[i, channel]), RADIUS)
            e = exponent(p, ball, DRAWS[2]) if 0 < ball < 1 else arb(0)
            if not e > cutoff:
                full = [v for row in exact_returns(other[i].tolist())[2:] for v in row[:5]]
                e = max(exponent(a,b,DRAWS[2]) for a,b in zip(truth, full))
            if not e > cutoff:
                unresolved.append(other[i].tolist())
            elif e.lower() < minimum:
                minimum = e.lower()
                binding = dict(competitor=other[i].tolist(), exponent=str(e))
    check(count == SUFFIXES-1, "competitor count")
    return dict(target=target, competitors=count, unresolved=unresolved,
                float_full=worst, float_half=worst/2,
                certified_floor_milli=int((1000*minimum).floor().unique_fmpz()) if count > len(unresolved) else None,
                binding=binding if count > len(unresolved) else None)


def certify():
    with ctx.workprec(192):
        prefix = prefix_certificate()
        synthetic = [[i]*20 for i in range(3)] + [np.random.default_rng(1399).integers(3,size=20).tolist()]
        return dict(prefix=prefix, threshold=str(arb(DEN).log()),
                    synthetic=list(map(screen, synthetic)),
                    benchmark=[screen(prices(row)) for row in archived()])


if __name__ == "__main__":
    result = certify()
    print(json.dumps(result, indent=2))
    check(all(not x["unresolved"] for x in result["benchmark"]), "separation incomplete")
