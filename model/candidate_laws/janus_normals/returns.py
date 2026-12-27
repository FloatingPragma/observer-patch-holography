"""Observe the direct return separately from the intermediate answer."""

from collections import Counter
from hashlib import sha256
import json
from math import fsum, log, sqrt
from multiprocessing import Pool
from pathlib import Path
from subprocess import run
import sys

from . import kernel, paired, return_net, trial
from ..janus import network
from .readout import classify
from ..janus.split_reader.turn import gram, pair


def independent(args):
    level, seed, hand = args
    pages, books, _ = return_net.settle(level, seed, hand, seed % 3)
    if books[0][-1] != books[-1][-1]:
        raise ValueError(f"Different endpoints at {seed}")
    book = [[[p.q, p.w, p.x, p.y] for p in books[0][-1][i][0]] for i in range(len(books))]
    return [seed, network.digest(pages, books), book]


def panel(level):
    near = network.levels()[level][0].across.tolist()
    used = set()
    for h in range(len(near)):
        src = return_net.route(near, h)
        if src is not None and h not in used and src not in used:
            used.update([src, h])
            yield src, h


def arm(root, pool, level, hand, count):
    first = 49800000 + 10000*level + 2500*trial.HANDS.index(hand)
    selected = list(panel(level))
    with kernel.install(root, hand, paired=True, use_return=True) as script:
        stream = run(["node", str(script), str(level), str(first), str(count)],
                     check=True, stdout=-1).stdout.splitlines()
    digest = sha256()
    rows = [Counter(), Counter()]
    args = [(level, seed, hand) for seed in range(first, first+count)]
    for line, check in zip(stream, pool.imap(independent, args), strict=True):
        observed = json.loads(line)
        if observed != check:
            raise ValueError(f"Different Collider settlement at {check[0]}")
        digest.update(line+b"\n")
        book = observed[2]
        for src, h in selected:
            p, v = book[h][0], book[src][0]
            rows[1][classify((p, v, book[h][2]))] += 1
            rows[0][classify((p, v, book[h][1]))] += 1
    return dict(level=level, hand=hand, first=first, count=count, digest=digest.hexdigest(),
                rows=[[[*key, n] for key, n in sorted(row.items())] for row in rows])


def measure(rows):
    terms = [[], [], []]
    size = 0
    for i, j, k, sign, n in rows:
        if i not in (2, 4):
            continue
        x, y = pair(i, j, k, -sign)
        for group, value in zip(terms, ((1 if i == 2 else -1)*gram(j), x/paired.S, y/paired.S), strict=True):
            group.append(value*n)
        size += n
    return size, sqrt(2*log(1440)/size), tuple(fsum(t)/size for t in terms)


def forecast(small):
    _, d, (_, x, y) = measure(small["rows"][0])
    def squares(a):
        return max(0, abs(a)-d)**2, (abs(a)+d)**2
    lx, ux = squares(x)
    ly, uy = squares(y)
    products = [2*i*j for i in (x-d,x+d) for j in (y-d,y+d)]
    return [((lx-uy)/paired.S, (ux-ly)/paired.S),
            (min(products)/paired.S, max(products)/paired.S)]


def records():
    return [json.loads(line) for line in Path(__file__).with_name("returns.jsonl").read_text().splitlines()]


if __name__ == "__main__":
    if len(sys.argv) > 1:
        with Pool(6) as pool:
            for level in range(2):
                for h in trial.HANDS:
                    data = arm(sys.argv[1], pool, level, h, 1024*(level+1))
                    print(json.dumps(data, separators=(",", ":")), flush=True)
    else:
        for record in records():
            print(record["level"], record["hand"], *map(measure, record["rows"]))
            if not record["level"]:
                print("Forecast", forecast(record))
