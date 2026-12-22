"""Which signed transfers are forced by 242's observed priority ordering?"""

from collections import Counter
from itertools import product
import json

from . import read, run

BALLOT = (243, 105, 254)
EDGES = (309, 168, 170)


def possibilities(word, closing, visits=None, adjacent=None):
    _, _, own, after = read.unpack(word)
    possible = {(after + b + win) // 2 for b in range(3) for win in range(2)}
    out = set()
    for loads in product(range(3), sorted(possible), range(3)):
        if adjacent is not None and loads[::2] != adjacent:
            continue
        priorities = []
        for h, meter, u in zip(BALLOT, closing, loads, strict=True):
            delta = (own - u) * (1 if h > 242 else -1)
            priorities.append(delta * meter - abs(delta) / 2)
        expected = tuple(
            BALLOT[k] for k in sorted(range(3), key=lambda j: -priorities[j])
        )
        if visits is None or expected == visits:
            out.add(loads[1] - after)
    return sorted(out)


def infer(d):
    w = d["word"][2]
    read.check(
        tuple(read.appointments(d, 0, 242)) == BALLOT
        and read.appointments(d, 2, 242)[-1] == 105,
        "different ballot or feeder",
    )
    local = int(w[242, 2])
    closing = d["close"][list(EDGES)]
    ordered = tuple(read.appointments(d, 3, 242))
    alone = possibilities(local, closing, ordered)
    before = possibilities(local, closing)
    sham = possibilities(local, closing, BALLOT)
    adjacent = tuple(int(w[h, 2]) // 3 % 3 for h in (243, 254))
    assisted = possibilities(local, closing, ordered, adjacent)
    # Only now consult the complete 105 record.
    read.check(tuple(read.appointments(d, 2, 105)[1:]) == (242, 107), "wrong fixture")
    a, _, x, _ = read.unpack(w[105, 2])
    actual = x - a
    read.check(
        a == local % 3
        and actual in assisted
        and set(assisted) <= set(alone) <= set(before),
        "truth lost",
    )
    return dict(
        local=alone, neighbours=assisted, prior=before, frozen=sham, actual=actual
    )


def summary(rows):
    def summarize(col):
        sizes = Counter(len(row[col]) for row in rows)
        exact = Counter(
            row[col][0]
            for row in rows
            if len(row[col]) == 1 and row[col][0] == row["actual"]
        )
        return dict(
            n=len(rows),
            choices=[sizes[i] for i in range(4)],
            identified=[exact[i] for i in (-1, 0, 1)],
            excluded=sum(row["actual"] not in row[col] for row in rows),
        )

    return {k: summarize(k) for k in ("prior", "local", "neighbours", "frozen")}


def report():
    rows = [
        dict(key=key, arm=setting[0], **infer(d))
        for key, setting, d in read.prior.packets(run.VIEW, run)
    ]
    return dict(
        panels={
            s: summary([t for t in rows if t["arm"] == s])
            for s in ("fresh", "mask", "cell")
        },
        trials=rows,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
