"""Two phase readings on complete, simultaneously enabled circuits of influence."""
from functools import cache
from hashlib import sha256
from math import asin, log, sqrt
from multiprocessing import Pool
import json
from pathlib import Path
import sys

from . import early, positive
from ..readout import signed
from ...janus.split_reader.turn import dot, weights


def panels():
    for level, record in enumerate(early.records()):
        rings = early.circuits(early.links(record["flags"]))
        names = [h for ring in rings for h in ring]
        if len(set(names)) != len(names) or not all(len(c) == 5 for c in rings):
            raise ValueError("Expected disjoint circuits of length five")
        count = record["count"]
        yield level, rings, record["first"]+count, count, False
        yield level, rings, 51400000+level*100000, (1024, 4096)[level], True


@cache
def bin_number(v, p, r):
    # Signed volume in the oriented chart. Two nonzero sizes and a zero.
    det = weights(p, v, r)[1]
    if abs(det) < 1e-8:
        return 0
    return (1 if det > 0 else -1)*(2 if abs(det) > .6 else 1)


def observe(book, ring, first, last, challenges=None):
    if any(book[h][0][3] < 0 for h in ring):
        return 0
    refs = [signed(book[h][0]) for h in ring]
    if any(abs(dot(p, refs[k-1])) == 1 for k, p in enumerate(refs)):
        return 1
    for k, (h, p) in enumerate(zip(ring, refs, strict=True)):
        v = refs[k-1]
        g = 1 if dot(v, p) > 0 else -1
        r = signed(book[h][1])
        tag = 1 if challenges is None else challenges[h]
        first[2+tag*g*bin_number(v, p, r)] += 1
        if abs(dot(p, r)) < 1:
            t = signed(book[h][2])
            last[2+g*bin_number(r, p, t)] += 1
    return 2


def count_panel(lines, level, rings, first, count, controlled):
    digest = sha256()
    start, end = [0]*5, [0]*5
    status = [0]*3
    for seed, (line, book) in zip(range(first, first+count), lines, strict=True):
        if json.loads(line)[0] != seed or len(book) != 20*4**level:
            raise ValueError("Unexpected opening")
        if controlled and not all(rows[0][3] == 1 for rows in book):
            raise ValueError("Failed preparation")
        digest.update(line+b"\n")
        for ring in rings:
            status[observe(book, ring, start, end)] += 1
    if sum(start) != 5*status[2]:
        raise ValueError("Incomplete circuits")
    return dict(level=level, first=first, count=count, controlled=controlled,
                digest=digest.hexdigest(), circuits=status, early=start, late=end)


def estimate(histogram):
    n = sum(histogram)
    if n < 1:
        raise ValueError("No complete circuit")
    a, b, _, c, d = histogram
    u, v = (sqrt((2/5)*(1+s/sqrt(5))) for s in (-1, 1))
    mean = 15*((c-b)*u+(d-a)*v)/(4*n)
    radius = 3*sqrt(5)/2*sqrt(2*log(320)/n)
    return mean, mean-radius, mean+radius


def bounds(row):
    """Upper bound on the mean circuit fraction, with the late angle calibrated."""
    _, low, _ = estimate(row["early"])
    _, _, high = estimate(row["late"])
    if high <= 0 or low > min(1, high):
        raise ValueError("No common first-quadrant fit in these intervals")
    cap = min(1, high)
    return tuple(1-asin(max(0, k*low-(k-1)*cap))/asin(cap) for k in (1, 5))


def records():
    path = Path(__file__).with_name("loops.jsonl")
    return [json.loads(row) for row in path.read_text().splitlines()]


if __name__ == "__main__":
    if len(sys.argv) > 1:
        with Pool(6) as pool:
            for panel in panels():
                index, _, start, size, control = panel
                stream = positive.launch(sys.argv[1], pool, index, start, size, control)
                print(json.dumps(count_panel(stream, *panel), separators=(",", ":")), flush=True)
    else:
        for record in records():
            print(record["first"], estimate(record["early"]), estimate(record["late"]),
                  bounds(record))
