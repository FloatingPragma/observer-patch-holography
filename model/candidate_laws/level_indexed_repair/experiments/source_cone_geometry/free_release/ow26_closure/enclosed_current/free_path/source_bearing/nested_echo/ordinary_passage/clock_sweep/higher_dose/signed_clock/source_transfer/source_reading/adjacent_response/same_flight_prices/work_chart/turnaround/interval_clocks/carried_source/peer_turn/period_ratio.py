"""Find every affine receipt-period ratio allowed by the two observers' entire books."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import gzip
import json

HERE = Path(__file__).resolve().parent


def receipt_order(pages, roster):
    # Number each end by its journal position. The nth issue on a contact
    # matches its nth receipt. A shared causal date must respect both orders.
    successors = defaultdict(set)
    sent, got = defaultdict(list), defaultdict(list)
    marks = {12: [], 16: []}
    for label, tape in pages.items():
        site = int(label)
        for index, op in enumerate(bytes.fromhex(tape)):
            e = (site, index)
            if index:
                successors[site, index-1].add(e)
            other = roster[label][int(op >= 3)][op % 3]
            if op < 3:
                sent[site, other].append(e)
            else:
                got[other, site].append(e)
                if site in marks:
                    marks[site].append(e)
    assert sent.keys() == got.keys()
    for edge in sent:
        for before, after in zip(sent[edge], got[edge], strict=True):
            successors[before].add(after)

    def future(e):
        seen = set()
        stack = list(successors[e])
        while stack:
            e = stack.pop()
            if e not in seen:
                seen.add(e)
                stack.extend(successors[e] - seen)
        return seen

    futures = {e: future(e) for events in marks.values() for e in events}
    assert all(e not in cone for e, cone in futures.items())
    lower, upper = [], []
    for (i, x), (j, y) in product(enumerate(marks[12]), enumerate(marks[16])):
        if y in futures[x]:
            lower.append((i,j))
        elif x in futures[y]:
            upper.append((i,j))
    return lower, upper, tuple(len(events) for events in marks.values())


def period_interval(lower, upper):
    # Put t12(i)=i, t16(j)=b+r*j. Eliminate the free offset b exactly.
    lo, hi, fixed_conflict = (Q(0), None), (None, None), None
    for (i,j), (k,l) in product(lower, upper):
        # i - j*r < b < k - l*r.
        coeff, rhs = l-j, k-i
        if not coeff:
            if rhs <= 0:
                fixed_conflict = ((i,j),(k,l))
            continue
        value = Q(rhs, coeff)
        if coeff < 0 and value > lo[0]:
            lo = value, ((i,j),(k,l))
        if coeff > 0 and (hi[0] is None or value < hi[0]):
            hi = value, ((i,j),(k,l))
    return lo, hi, fixed_conflict


def run():
    with gzip.open(HERE / "books.json.gz", "rt") as stream:
        data = json.load(stream)
    for name, row in data["arms"].items():
        lower, upper, sizes = receipt_order(row["books"], data["roster"])
        lo, hi, clash = period_interval(lower, upper)
        print(name, sizes, str(lo[0]), str(hi[0]), lo[1], hi[1], clash)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run()
