"""Audit which second reports reveal the sign issued after confirmation."""
from hashlib import sha256
import json
from math import log, sqrt
from multiprocessing import Pool
from pathlib import Path
import sys

from . import arrival, challenge_kernel, early, loops, measure
from ...janus import network


def score(book, receipts, scores):
    """Use one receipt and two answers per comparison. Never use a private tape."""
    if sorted((i, j) for i, j, _, _ in receipts) != sorted(scores):
        raise ValueError("Missing or repeated challenge")
    signs = {}
    for i, j, sent, heard in receipts:
        if sent not in (-1, 1) or sent != heard or j in signs:
            raise ValueError("Inconsistent local receipts")
        signs[j] = heard
        v, r = loops.signed(book[i][0]), loops.signed(book[j][1])
        code = 3 if r == v else 0 if r == network.opp[v] else (
            2 if network.side(v, r) > 0 else 1)
        raw, corrected = scores[i, j]
        raw[code] += 1
        corrected[code if heard == 1 else 3-code] += 1
    return signs


def trial(root, pool, level, *, count=None):
    first = 52000000+level*100000
    if count is None:
        count = (1024, 4096)[level]
    links = early.links(arrival.records()[level]["flags"])
    rings = early.circuits(links)
    scores = {key: ([0]*4, [0]*4) for key in links}
    before, after = [0]*5, [0]*5
    status = [0]*3
    digest = sha256()
    sequence = measure.verified(root, pool, level, first, count,
                                challenge_kernel.install, challenge_kernel.independent)
    for seed, (line, book) in zip(range(first, first+count), sequence, strict=True):
        index, _, _, receipts = json.loads(line)
        if seed != index or any(home[0][3] != 1 for home in book):
            raise ValueError("Different opening")
        digest.update(line+b"\n")
        signs = score(book, receipts, scores)
        for ring in rings:
            status[loops.observe(book, ring, before, after, signs)] += 1
    return dict(level=level, first=first, count=count, digest=digest.hexdigest(),
                circuits=status, early=before, late=after,
                scores=[[i, j, a, b] for (i, j), (a, b) in scores.items()])


def estimate(histogram):
    n = sum(histogram)
    if len(histogram) == 4:
        mean, _, _ = early.limits(histogram)
        width = 1
    else:
        mean, _, _ = loops.estimate(histogram)
        width = 3*sqrt(5)/2
    delta = width*sqrt(2*log(5840)/n)
    return mean, mean-delta, mean+delta


def report(row):
    raw_errors, bad, matches = [], [], []
    covered, lower = [], []
    for _, _, a, b in row["scores"]:
        matches.append(b[0]+b[-1])
        raw_errors.append(a[0])
        bad.append(b[0])
        for hist, expected in ((a, 0), (b, 1/3)):
            _, lo, hi = estimate(hist)
            covered.append(lo <= expected <= hi)
            if expected:
                lower.append(lo)
    return dict(matched=sum(matches), least=min(matches), misses=sum(bad),
                uncorrected=sum(raw_errors), uncovered=covered.count(False),
                minimum=min(lower), early=estimate(row["early"]), late=estimate(row["late"]))


def records():
    path = Path(__file__).with_name("challenge.jsonl")
    return [json.loads(row) for row in path.read_text().splitlines()]


if __name__ == "__main__":
    if len(sys.argv) > 1:
        with Pool(6) as pool:
            for index in (0, 1):
                print(json.dumps(trial(sys.argv[1], pool, index), separators=(",", ":")), flush=True)
    else:
        for record in records():
            print(record["first"], report(record))
