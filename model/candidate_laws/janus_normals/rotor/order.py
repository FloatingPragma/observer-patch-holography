"""Does the sender recognize the order of the two axes from its incoming pages?"""

from collections import Counter
from functools import cache
from hashlib import sha256
import json
from math import cos, fsum, log, pi, sin, sqrt
from multiprocessing import Pool
from pathlib import Path
import sys

import numpy as np

from . import changing, measure
from .. import law, return_net, settings
from ..readout import signed

RELEASES = [(50400000, 2048), (50500000, 20480)]


def independent(args):
    level, seed = args
    pages, books, _ = return_net.settle(level, seed, 1, seed % 3, service=changing.reply,
                                        prepare=changing.preparation)
    if books[0][-1] != books[-1][-1]:
        raise ValueError(f"Different endpoints at {seed}")
    near = law.network.levels()[level][0].across.tolist()
    for src, row in enumerate(near):
        h = row[0]
        if near[h][2] == src:
            # At the sender, slot zero holds all three replies from the returning home.
            incoming = books[src][0][src][1][0]
            if len(incoming) != 3 or incoming != books[h][0][h][0]:
                raise ValueError(f"Incomplete prefix at {seed}, sender {src}")
    book = [[[p.q, p.w, p.x, p.y] for p in books[0][-1][i][0]] for i in range(len(books))]
    return [seed, law.network.digest(pages, books), book]


def compact(p, b, v, t):
    for anchor in (b, v, *law.PORTS):
        if anchor not in (p, law.network.opp[p]):
            image = settings.alignment(p, anchor)
            return image[b], image[v], image[t]
    raise ValueError("No second direction")


def release(root, pool, level, first, count):
    selected = measure.panels(level)
    digest = sha256()
    groups = {name: Counter() for name in selected}
    lines = measure.verified(root, pool, level, first, count, changing.install, independent)
    for line, book in lines:
        digest.update(line+b"\n")
        for name, contacts in selected.items():
            for src, h in contacts:
                p, b, t = map(signed, book[h])
                v = signed(book[src][0])
                groups[name][compact(p, b, v, t)] += 1
    return dict(level=level, first=first, count=count, digest=digest.hexdigest(),
                rows={name: [[*k, n] for k, n in sorted(group.items())]
                      for name, group in groups.items()})


def turn(p, v):
    return cos(pi/5)*v+(1-cos(pi/5))*(p@v)*p+sin(pi/5)*np.cross(v, p)


@cache
def forecast(i, j, k):
    p, b, v = law.V[[i, j, k]]
    u = turn(b, turn(p, v))
    rivals = (turn(p, turn(b, v)), turn(p, turn(p, v)), turn(b, v))
    axes = [u]
    targets = [1/3]
    for w in rivals:
        size = np.linalg.norm(u-w)
        axes.append((u-w)/size if size > 1e-10 else np.zeros(3))
        targets.append(float(size/6) if size > 1e-10 else 0.)
    return np.array(axes), targets


def score(rows):
    size = sum(row[-1] for row in rows)
    sums = [([], []) for _ in range(4)]
    for b, v, t, n in rows:
        axes, target = forecast(0, b, v)
        for (observed, expected), x, y in zip(sums, axes@law.V[t], target, strict=True):
            observed.append(n*float(x))
            expected.append(n*y)
    return size, sqrt(2*log(640)/size), [(fsum(x)/size, fsum(y)/size) for x, y in sums]


def records():
    return [json.loads(line) for line in Path(__file__).with_name("order.jsonl").read_text().splitlines()]


if __name__ == "__main__":
    if len(sys.argv) > 1:
        if not __debug__:
            raise RuntimeError("Enable assertions")
        with Pool(6) as pool:
            for level, args in enumerate(RELEASES):
                print(json.dumps(release(sys.argv[1], pool, level, *args), separators=(",", ":")), flush=True)
    else:
        for record in records():
            for name, rows in record["rows"].items():
                print(name, *score(rows))
