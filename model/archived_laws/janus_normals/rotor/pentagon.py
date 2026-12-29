"""Report both the single-page marginals and the feedback visible across pages."""
from functools import partial
from hashlib import sha256
import json
from math import log, sqrt
from multiprocessing import Pool
from pathlib import Path
import sys

from . import loops, measure, pentagon_kernel as kernel, rate, retain
from ...janus import network


def stream(root, pool, level, first, count, control):
    return measure.verified(root, pool, level, first, count, partial(kernel.install, control=control),
                            partial(kernel.independent, control=control))


def score(home, u, total):
    r = loops.signed(home[1])
    q, w, _, _ = home[2]
    axis = rate.same(u, r)
    if rate.same(u, q) != axis or r == network.opp[u]:
        raise ValueError("Unexpected line class")
    signed = w*network.side(u, q)
    if axis:
        total[0] += 1
        total[1] += signed
    else:
        total[2] += signed
        if network.side(u, r) < 0:
            along = network.pole(q, -network.side(q, u))
            near = along == r or (network.side(r, along) > 0 and loops.bin_number(r, u, along) > 0)
            total[3] += 1
            total[4] += near
            total[5] += signed


def trial(root, pool, level, *, count=None):
    if count is None:
        count = (2048, 4096)[level]
    first = 53400000+level*100000
    sources = retain.records()[level]["sources"]
    totals = [[0]*6 for _ in range(2)]
    digests = [sha256(), sha256()]
    changed = [[0, 0] for _ in sources]
    work = [stream(root, pool, level, first, count, c) for c in (False, True)]
    for seed, row, twin in zip(range(first, first+count), *work, strict=True):
        for (line, book), digest in zip([row, twin], digests, strict=True):
            if json.loads(line)[0] != seed or len(book) != len(sources):
                raise ValueError("Unexpected opening")
            digest.update(line+b"\n")
        for j, i in enumerate(sources):
            a, b = row[1][j], twin[1][j]
            if a[:2] != b[:2]:
                raise ValueError("Changed early pages")
            u = loops.signed(row[1][i][0])
            score(a, u, totals[0])
            score(b, u, totals[1])
            changed[j][0] += not rate.same(a[2][0], b[2][0])
            changed[j][1] += loops.signed(a[2]) != loops.signed(b[2])
    return dict(level=level, first=first, count=count, digests=[d.hexdigest() for d in digests],
                totals=totals, changed=changed)


def estimates(row):
    n = len(row["changed"])*row["count"]
    d = 1/sqrt(5)
    b = (4*(2+sqrt(5))/5-3/5)/5
    targets = [(1/3, (1+sqrt(5))/6, 1/6, 0, (4*(sqrt(5)-2)/5+3/5)/5),
               ((1+b)/6, (1+5*d*b)/6, 1/6, 4/5, -b)]
    for counts, target in zip(row["totals"], targets, strict=True):
        aligned, a, other, k, near, final = counts
        means = (a+d*other)/n, (a+other)/n, aligned/n, near/k, final/k
        bounds = [r*sqrt(log(800)/(2*m)) for r, m in zip((2, 2, 1, 1, 2), (n, n, n, k, k))]
        yield list(zip(means, bounds, target, strict=True))


def records():
    path = Path(__file__).with_name("pentagon.jsonl")
    return [json.loads(row) for row in path.read_text().splitlines()]


if __name__ == "__main__":
    if len(sys.argv) > 1:
        with Pool(6) as pool:
            for level in (0, 1):
                print(json.dumps(trial(sys.argv[1], pool, level), separators=(",", ":")), flush=True)
    else:
        for record in records():
            print(record["first"], record["digests"])
            for arm in estimates(record):
                for mean, bound, target in arm:
                    print(f"{mean:.6f} +/- {bound:.6f} vs {target:.6f}")
