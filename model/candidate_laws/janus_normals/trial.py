"""Only released pages reach the measurement. Check every settlement separately."""

from collections import Counter
from hashlib import sha256
import json
from math import fsum, log, sqrt
from multiprocessing import Pool
from subprocess import run
import sys

from . import kernel, law
from ..janus import network
from .readout import classify
from ..janus.split_reader.turn import gram, pair

HANDS = (1, -1, 0)


def independent(args):
    level, seed, hand, paired = args
    pages, balls, _, _ = law.settle(level, seed, hand, seed % 3, paired)
    if balls[0][-1] != balls[-1][-1]:
        raise ValueError(f"Different endpoints at {seed}")
    book = [[[p.q, p.w, p.x, p.y] for p in balls[0][-1][i][0]] for i in range(len(balls))]
    return [seed, network.digest(pages, balls), book]


def arm(root, pool, level, hand, count=512):
    first = 49600000 + 10000*level + 1000*HANDS.index(hand)
    return release(root, pool, level, hand, first, count)


def release(root, pool, level, hand, first, count, paired=False):
    with kernel.install(root, hand, paired) as script:
        stream = run(["node", str(script), str(level), str(first), str(count)],
                     check=True, stdout=-1).stdout.splitlines()
    digest = sha256()
    histogram = Counter()
    args = [(level, seed, hand, paired) for seed in range(first, first+count)]
    for line, check in zip(stream, pool.imap(independent, args), strict=True):
        observed = json.loads(line)
        if observed != check:
            raise ValueError(f"Different Collider settlement at {check[0]}")
        digest.update(line+b"\n")
        histogram.update(map(classify, observed[2]))
    return dict(level=level, hand=hand, first=first, count=count, digest=digest.hexdigest(),
                rows=[[*key, n] for key, n in sorted(histogram.items())])


def scores(data):
    h = data["hand"]
    terms = [[], [], []]
    repeats = n = 0
    norm = sqrt(1+(h*law.K)**2)
    for i, j, k, sign, count in data["rows"]:
        if 6 in (i, k):
            raise ValueError("Reversal on an adjacent repeat")
        repeats += count*((i == 0) + (k == 0))
        if not i:
            continue
        # The stored orientation is r.(p cross v). The tie uses v cross p.
        x, y = pair(i, k, j, -sign)
        e, f = x/law.S, y/law.S
        score = (gram(k)+h*law.K*f)/norm
        for items, value in zip(terms, (e, f, score), strict=True):
            if abs(value) > 1+1e-12:
                raise ValueError("Non-unit projection")
            items.append(count*value)
        n += count
    return repeats, n, sqrt(2*log(720)/n), [fsum(row)/n for row in terms], [0, h*law.K/3, norm/3]


if __name__ == "__main__":
    with Pool(6) as pool:
        for level in (0, 1):
            for hand in HANDS:
                data = arm(sys.argv[1], pool, level, hand)
                print(json.dumps(data, separators=(",", ":")), flush=True)
                print(level, hand, *scores(data), file=sys.stderr)
