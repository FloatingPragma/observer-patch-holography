"""Exact upper-sector marginal of ready and payment records through first departure."""

from functools import cache
from hashlib import sha256
from pathlib import Path
import gzip
import json
from math import exp

import numpy as np

from model.candidate_laws.duet import candidate as law

SEED = 202612220124
PATH = Path(__file__).with_suffix(".json.gz")
PANELS = {18: {1: 6144, -1: 6144, 0: 2048}, 7: {1: 256, -1: 256, 0: 256}}
STAR = (0, 1, 4, 6)


@cache
def settings():
    sim = law.ExponentialRepair(np.ones(20, int), *law.graph())
    table = []
    for kind, size, n in (("load", 30, 2), ("face", 12, 5), ("reserve", 30, 2)):
        for k in range(size):
            for choice in range(n):
                op = law.Opportunity(kind, k, choice)
                table.append((op, tuple(map(int, sim.actors(op)))))
    return tuple(table)


@cache
def ready(halves):
    return exp((law.GAMMA - halves / 2) / 16)


def cost(product, dest):
    return {1: 1 + 2 * product, 4: 1, 6: -1}[dest]


def trial(q, product, index):
    rng = np.random.default_rng([SEED, q, product + 1, index])
    table = settings()
    t = 1 - 2 * (index % 2)
    stock = [6] * 20
    for h in STAR:
        stock[h] = q
    offers = []
    # One uniform for the setting, one for each possible participant.
    # Skip unused uniforms even on a refusal.
    for _ in range(8192):
        for draw in rng.random((128, 6)).tolist():
            a = int(1200 * draw[0])
            k = (
                a // 13
                if a < 780
                else (60 + (a - 780) // 5 if a < 1080 else 120 + (a - 1080) // 2)
            )
            op, homes = table[k]
            mask = sum(
                (draw[j + 1] < ready(stock[h])) << j for j, h in enumerate(homes)
            )
            offers.append(k * 32 + mask)
            if mask + 1 != (1 << len(homes)):
                continue
            if op.kind == "reserve":
                h = homes[op.choice]
                if stock[h] > 6:
                    stock[h] -= 1
                    stock[homes[1 - op.choice]] += 1
            elif op.kind == "load" and homes[0] == 0 and op.choice == int(t < 0):
                dest = homes[1]
                c = cost(product, dest)
                if min(stock[0], stock[dest]) - c >= 6:
                    # The travelling upper ray's next answer has this law on
                    # every setting, independent of the new single's meters.
                    return [offers, int(rng.random() < ready(stock[0] - c))]
    raise AssertionError("unresolved release")


def generate():
    if not __debug__:
        raise RuntimeError("Use assertions")
    runs = [
        [q, p, [trial(q, p, i) for i in range(n)]]
        for q, arm in PANELS.items()
        for p, n in arm.items()
    ]
    raw = json.dumps(runs, separators=(",", ":")).encode()
    if not PATH.exists():
        PATH.write_bytes(gzip.compress(raw, compresslevel=6, mtime=0))
    assert raw == gzip.decompress(PATH.read_bytes())
    print(sha256(raw).hexdigest(), len(raw))


if __name__ == "__main__":
    generate()
