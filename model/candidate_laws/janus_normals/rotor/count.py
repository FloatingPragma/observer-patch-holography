"""What can two endpoint directions and one intermediate mark time?"""
from hashlib import sha256
import json
from math import log, sqrt
from multiprocessing import Pool
from pathlib import Path
import sys

from . import loops, measure, nearest, relay, request
from ...janus import network


def read(book, path, bins):
    i, k, j = path
    v = loops.signed(book[i][0])
    a, q = book[k][2][0], book[j][2][0]
    for hist, x, y in zip(bins, (v, a, v), (a, q, q), strict=True):
        hist[3-request.classify(x, y)] += 1
    r = loops.signed(book[j][1])
    match = r in (v, network.opp[v])
    prediction = network.pole(v, network.side(v, q))
    return match, match and r != prediction


def trial(root, pool, level, *, count=None):
    if count is None:
        count = (1024, 4096)[level]
    first = 52600000+level*100000
    paths = [line[:3] for line in relay.records()[2*level]["hits"]]
    digest = sha256()
    bins = [[0]*4 for _ in range(3)]
    hit = [[0, 0] for _ in paths]
    last_bad = positive = 0
    work = measure.verified(root, pool, level, first, count, nearest.install, nearest.independent)
    for seed, (line, book) in zip(range(first, first+count), work, strict=True):
        if json.loads(line)[0] != seed:
            raise ValueError("Unexpected opening")
        digest.update(line+b"\n")
        positive += sum(home[0][3] > 0 for home in book)
        for path, pair in zip(paths, hit, strict=True):
            matched, error = read(book, path, bins)
            pair[0] += matched
            pair[1] += error
        # The hidden question is unmasked only for this check.
        for i, _, j in paths:
            last_bad += int(network.side(book[i][1][0], book[j][2][0]) < 0)
    return dict(level=level, first=first, count=count, digest=digest.hexdigest(),
                positive=positive, hist=bins, last_bad=last_bad,
                hits=[[*path, *pair] for path, pair in zip(paths, hit, strict=True)])


def bounds(row):
    head, tail, total = row["hist"]
    n = sum(total)
    delta = sqrt(log(1200)/(2*n))

    def rare(events):
        return 1. if events else 1-1200**(-1/n)

    # Counts of fresh transitions may vary. Each interval uses a mixture
    # independent of the line draws. No independence between intervals.
    # The mean score is 5/6 at one step and nonpositive at all other counts.
    same = head[0]/n+delta
    negative = rare(head[2]+head[3])
    first = min(1., max(0., (6/5)*(1-same-3*negative)))
    tail_many = min(1., (108/5)*rare(tail[3]))
    second = max(0., (18/5)*(tail[2]/n-delta-tail_many/2))
    return dict(n=n, delta=delta, first=first, second=second,
                joint=max(0., first+second-1), final_negative=rare(row["last_bad"]))


def parity_bound(histogram):
    """Use only the four simultaneous endpoint intervals, with no parity label."""
    weights = (79, -5, 247, -1289)
    n = sum(histogram)
    score = sum(w*k for w, k in zip(weights, histogram, strict=True))/n
    lower = score-sum(map(abs, weights))*sqrt(log(1200)/(2*n))
    return max(0., (lower-9)*3/55)


def records():
    path = Path(__file__).with_name("count.jsonl")
    return [json.loads(row) for row in path.read_text().splitlines()]


if __name__ == "__main__":
    if len(sys.argv) > 1:
        with Pool(6) as pool:
            for level in (0, 1):
                print(json.dumps(trial(sys.argv[1], pool, level), separators=(",", ":")), flush=True)
    else:
        for record in records():
            print(record["first"], bounds(record), parity_bound(record["hist"][2]))
