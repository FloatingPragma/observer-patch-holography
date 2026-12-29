"""Test one turn at every home, retaining both raw and recoded contrasts."""
from collections import Counter
from functools import cache
from hashlib import sha256
import json
from math import cos, fsum, log, pi, sin, sqrt
from multiprocessing import Pool
from pathlib import Path
import sys

from . import arrival, early, loops, measure, nearest, relay
from .. import return_net
from ...janus import network


ROOT = sqrt(5)
RHO = (1+ROOT)/6
C, S = cos(pi/5), sin(pi/5)
VOLUMES = [0.] + [sqrt((2/5)*(1+s/ROOT)) for s in (-1, 1)]


def contacts(level, first):
    # Match the frozen groups against both collectors on this preparation.
    seals, hashes = [], []
    for seed in range(first, first+12):
        asks = nearest.Nearest(level, seed, -1)
        pages, books, _ = return_net.settle(level, seed, 1, seed % 3, prepare=asks.prepare,
                                           service=nearest.respond, challenge=asks, advance=asks)
        if books[0][-1] != books[-1][-1]:
            raise ValueError("Collectors disagree")
        seals.append(books[0][-1])
        hashes.append(network.digest(pages, books))
    links = early.links(arrival.records()[level]["flags"])
    paths, chosen = relay.contacts(relay.chart(seals), links)
    panel = relay.records()[2*level]
    if ([list(p) for p in paths] != [p[:3] for p in panel["hits"]] or
            [list(p) for p in chosen] != panel["chosen"]):
        raise ValueError("Different relay chart")
    sources = {j: i for i, j in links}
    groups = ["direct" if h in sources else "local" for h in range(len(seals[0]))]
    for path in paths:
        groups[path[2]] = "relay" if path in chosen else None
    return sources, groups, hashes


def same(x, y):
    return x in (y, network.opp[y])


@cache
def components(p, r, t):
    # Return the aligned count and integer coordinates of X and Y.
    # X=(a+b sqrt(5))/5, Y=d VOLUMES[1]+e VOLUMES[2].
    if same(p, r):
        return 1, 0, 0, 0, 0
    if same(p, t):
        return 0, 0, 0, 0, 0
    if same(r, t):
        return 0, 4*network.side(r, t), 0, 0, 0
    y = loops.bin_number(r, p, t)
    return (0, -network.side(p, r)*network.side(p, t), network.side(t, r),
            y if abs(y) == 1 else 0, y//2 if abs(y) == 2 else 0)


@cache
def contrast(p, u, q):
    # Pool settings only by the coefficients that determine both raw means.
    return (network.side(u, q)*(2 if same(u, q) else 1), *components(p, u, q)[1:])


def predictions(key):
    k, a, b, d, e = key
    raw = k/2 if abs(k) == 2 else k/ROOT
    change = (C-1)*(a+b*ROOT)/5 + S*(d*VOLUMES[1]+e*VOLUMES[2])
    return raw/3, change/3


def read(book, sources, groups, homes, coded, raw):
    first = [loops.signed(page[0]) for page in book]
    for h, (_, middle, last) in enumerate(book):
        p = u = first[h]
        q = last[0]
        if h in sources:
            v = first[sources[h]]
            p = network.pole(p, network.side(p, v))
            u = network.pole(v, network.side(v, q))
        r = loops.signed(middle)
        g = network.side(p, r)
        key = contrast(p, u, q)
        # The predictors above have no access to the terminal verdict.
        w = last[1]
        for i, step in enumerate(components(p, r, network.pole(q, w))):
            homes[h][i] += step
        group = groups[h]
        if group is not None:
            coded[group][int(same(p, q))][int(g*w*network.side(p, q) > 0)] += 1
            raw[group][key, w] += 1


def trial(root, pool, level, *, count=None):
    if count is None:
        count = (4096, 8192)[level]
    first = 52800000+level*100000
    sources, groups, checks = contacts(level, first)
    digest = sha256()
    homes = [[0]*5 for _ in groups]
    coded = {g: [[0, 0], [0, 0]] for g in ("local", "direct", "relay")}
    raw = {g: Counter() for g in coded}
    work = measure.verified(root, pool, level, first, count, nearest.install, nearest.independent)
    for seed, (line, book) in zip(range(first, first+count), work, strict=True):
        index, signature, _ = json.loads(line)
        if index != seed or len(book) != len(groups):
            raise ValueError("Unexpected opening")
        if seed-first < len(checks) and checks[seed-first] != signature:
            raise ValueError("Different calibration")
        digest.update(line+b"\n")
        read(book, sources, groups, homes, coded, raw)
    return dict(level=level, first=first, count=count, digest=digest.hexdigest(),
                homes=homes, coded=coded,
                raw={g: [[*k, w, n] for (k, w), n in sorted(hist.items())]
                     for g, hist in raw.items()})


def interval(mean, width, n):
    delta = width*sqrt(log(12720)/(2*n))
    return mean, mean-delta, mean+delta


def individual(row):
    count = row["count"]
    for aligned, a, b, d, e in row["homes"]:
        n = count-aligned
        yield (interval((aligned+n/ROOT)/count, 1-1/ROOT, count),
               interval(3*(a+b*ROOT)/(4*n), 3*ROOT, n),
               interval(15*(d*VOLUMES[1]+e*VOLUMES[2])/(4*n), 3*ROOT, n))


def pooled(row):
    for group, pairs in row["coded"].items():
        signed = [interval((y-x)/(x+y), 2, x+y) for x, y in pairs]
        values, targets = [], []
        n = 0
        for *key, w, count in row["raw"][group]:
            base, diff = predictions(key)
            direction = (diff > 1e-10)-(diff < -1e-10)
            values.append(direction*count*(w-base))
            targets.append(direction*count*diff)
            n += count
        if n != sum(map(sum, pairs)):
            raise ValueError("Different pools")
        yield group, signed, interval(fsum(values)/n, 2, n), fsum(targets)/n


def records():
    path = Path(__file__).with_name("rate.jsonl")
    return [json.loads(row) for row in path.read_text().splitlines()]


if __name__ == "__main__":
    if len(sys.argv) > 1:
        with Pool(6) as pool:
            for level in (0, 1):
                print(json.dumps(trial(sys.argv[1], pool, level), separators=(",", ":")), flush=True)
    else:
        for record in records():
            print(record["first"], record["digest"])
            for means in zip(*individual(record), strict=True):
                print(min(m[0] for m in means), max(m[0] for m in means),
                      max(m[1] for m in means), min(m[2] for m in means))
            for result in pooled(record):
                print(*result)
