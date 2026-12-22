"""Enumerate target support without passing a preparation constraint to the reader."""
from collections import defaultdict
from itertools import combinations
import sys

from flint import arb, ctx
import numpy as np

from .bounds import SUFFIXES, alphabet
from .design import A, NEIGH, check


def groups():
    # Least significant trit first in both halves.
    edges = list(zip(*np.triu(A, 1).nonzero()))
    edges = [(int(i),int(j)) for i,j in edges if 5 not in (i,j)]
    targets = defaultdict(set)
    matchings = 0
    for matching in combinations(edges,4):
        used = set(sum(matching, ()))
        if len(used) != 8:
            continue
        matchings += 1
        base = 3**5 + sum(3**i + 2*3**j for i,j in matching)
        for four in combinations(sorted(set(range(20))-used-{5}),4):
            suffix,prefix = divmod(base+sum(3**i for i in four), SUFFIXES)
            targets[prefix].add(suffix)
    check(matchings == 6093 and len(targets) == 2420
          and sum(map(len,targets.values())) == 1185251, "support inventory")
    return targets


def decode(code):
    return [code//3**i % 3 for i in range(10)]


def emit(targets, out):
    with ctx.workprec(192):
        rates = alphabet()
        check(all(abs(x-arb(float(x))) < 2**-52 for x in rates), "rate precision")
        print(*map(float, rates), file=out)
    for row in NEIGH:
        print(*row, file=out)
    for prefix in sorted(targets):
        print(prefix, len(targets[prefix]), *sorted(targets[prefix]), file=out)


if __name__ == "__main__":
    emit(groups(), sys.stdout)
