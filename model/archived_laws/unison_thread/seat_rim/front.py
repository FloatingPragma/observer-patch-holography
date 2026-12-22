"""What part of write 5 reaches the receiver in the final delivery sweep?"""

from collections import Counter
from itertools import product
import json
from math import log

import numpy as np

from . import read, repeat_run, partition_run

SEATS = (read.eight.SITES, read.FIRST, read.PAYLOAD)
OBSERVERS = (0, 319, 294, 258)


def fronts(neighbours, h):
    seen = {h}
    while True:
        yield seen
        if len(seen) == len(neighbours):
            return
        larger = seen.union(*(map(int, neighbours[j]) for j in seen))
        read.check(len(larger) > len(seen), "disconnected")
        seen = larger


def report():
    exps = [read.r, repeat_run, partition_run]
    records = [
        case
        for e in exps
        for case in json.loads((e.VIEW / "manifest.json").read_bytes())[
            "cases"
        ].values()
    ]
    cumulative = []

    def panels():
        for e in exps:
            yield from read.packets(e.VIEW, e)
            cumulative.append(len(whole))

    whole = {}
    words = [{}, {}, {}]
    n = 0
    outside = np.array(sorted(set(range(320)) - set(sum(SEATS, ()))))
    for key, setting, a in panels():
        w = a["word"][4]
        if not n:
            links = a["neighbors"]
            bg = w[outside]
        n += 1
        read.check(
            np.array_equal(links, a["neighbors"]) and np.array_equal(bg, w[outside]),
            "background",
        )
        final = w[:, 2] // 3 % 3
        seats = []
        for j, G in enumerate(SEATS):
            (obj,) = np.flatnonzero(final[list(G)] == (2 if j == 0 else 0))
            i = int(obj)
            seats.append(i)
            value = w[list(G)]
            read.check(
                np.array_equal(words[j].setdefault(i, value), value),
                "residual joint choice",
            )
        read.check(
            whole.setdefault(tuple(seats), w.tobytes()) == w.tobytes(),
            "multiple histories",
        )
    read.check(all(len(d) == len(G) for d, G in zip(words, SEATS)), "missing")
    read.check(len(whole) == 128, "incomplete register")
    panel = {}
    for h in OBSERVERS:
        rows = []
        for t, seen in enumerate(fronts(links, h)):
            sizes = []
            labels = []
            for j, G in enumerate(SEATS):
                idx = [i for i, p in enumerate(G) if p in seen]
                observed = [words[j][i][idx].tobytes() for i in range(len(G))]
                count = Counter(observed)
                labels.append(observed)
                sizes.append([count[k] for k in observed])
            targets = {}
            for key, raw in whole.items():
                sym = tuple(label[i] for label, i in zip(labels, key))
                block = (
                    np.frombuffer(raw, dtype=np.uint8)
                    .reshape(320, 3)[sorted(seen)]
                    .tobytes()
                )
                read.check(targets.setdefault(sym, block) == block, "word mismatch")
            read.check(len(set(targets.values())) == len(targets), "lost class")
            direct = Counter(
                tuple(label[i] for label, i in zip(labels, key)) for key in whole
            )
            for k in whole:
                actual = direct[tuple(label[i] for label, i in zip(labels, k))]
                read.check(
                    actual == int(np.prod([v[i] for v, i in zip(sizes, k)])),
                    "factorization",
                )
            # Mean log class size for sharp gate choice, then subtract.
            li, lo = [sum(map(log, v)) / 4 for v in (sizes[0][:4], sizes[0][4:])]
            base = li + sum(sum(map(log, v)) / 4 for v in sizes[1:])
            rows.append(
                dict(
                    delay=t,
                    origins=len(seen),
                    completions=sizes,
                    intercept=base,
                    slope=lo - li,
                )
            )
        for rec in records:
            (seal,) = [s for s in rec["seals"] if s["receiver"] == h]
            read.check(seal["seal"] - rec["writes"] == len(rows), "wrong seal")
        panel[h] = rows
    positive = [
        row["slope"] for series in panel.values() for row in series if row["slope"] > 0
    ]
    ratios = [read.stat(1, g)["b"] / read.stat(0, g)["b"] for g in (0, 1)]
    read.check(
        max(positive) / min(positive) <= 4.00000000001 and min(ratios) > 2.1,
        "two sizes",
    )
    return dict(
        scaled_area_ratios=ratios,
        readings=n,
        joint_observed=cumulative,
        missing=[k for k in product(range(8), range(4), range(4)) if k not in whole],
        fronts=panel,
    )


if __name__ == "__main__":
    r = report()
    print(json.dumps(r, indent=1))
