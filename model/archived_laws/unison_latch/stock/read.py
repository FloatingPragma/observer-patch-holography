"""The C,D comparison at the first outer encounters of each admitted write."""

from collections import Counter
from itertools import islice
import json
from math import log
from pathlib import Path

import numpy as np

from ...unison_reply import front, packet
from .. import acquire

HERE = Path(__file__).parent
OUT = HERE / "read.json"
# What the two first-contact reports can distinguish, in C,A,B,D order.
PAIRS = (("received", "far"), ("held", "far"), ("far", "held"), ("far", "received"))


def eligible(lab, start):
    """Use current visit lists and loads before the first comparison."""
    seen = set()
    for a, appointment in enumerate(lab):
        b, c, _ = map(int, appointment)
        d = int(lab[b, 1])
        if a >= b or (lab[b, 0], lab[c, 0], lab[d, 0]) != (a, a, b):
            continue
        row = (c, a, b, d)
        if len(set(row)) != 4 or seen.intersection(row):
            raise ValueError("overlapping appointments")
        seen.update(row)
        if start[c] == start[d] == 1 and ((start[a] == 1) != (start[b] == 1)):
            yield row


def symbol(word):
    own, peer, after, other = (int(word) // f % 3 for f in (27, 9, 3, 1))
    if own != 1 or sorted((own, peer)) != sorted((after, other)):
        raise ValueError("unexpected outside report")
    if after != 1:
        return "received"
    return "far" if peer == 1 else "held"


def compare(info, tape):
    """Decode only the endpoint reports, then audit against the other two homes."""
    start = np.asarray(info["initial_loads"])
    for k, (lab, w) in enumerate(zip(tape["lab"], front._words(info), strict=True), 1):
        np.testing.assert_array_equal(start, w[:, 0] // 27)
        for row in eligible(lab, start):
            c, a, b, d = row
            words = [int(w[c, 0]), int(w[d, 0])]
            pair = tuple(map(symbol, words))
            seat = PAIRS.index(pair)
            loads = start[list(row)].tolist()
            expected = [1] * 4
            expected[seat] = loads[1] + loads[2] - 1
            actual = w[list(row), [0, 1, 1, 0]] // 3 % 3
            np.testing.assert_array_equal(expected, actual)
            yield dict(
                write=k,
                homes=list(row),
                opening=loads,
                words=words,
                reports=list(pair),
                seat="CABD"[seat],
            )
        start = w[:, 2] // 3 % 3


def entropy(p):
    return -sum(x * log(x) for x in p if x)


def budget(observations, censor):
    """Count distinct joint symbols per D symbol. Merge collisions before counting."""
    alphabet = Counter(censor(c, d) for c, d in PAIRS)
    measured = Counter(censor(*obs["reports"]) for obs in observations)
    if not set(measured).issubset(alphabet):
        raise ValueError("unexpected report")
    sizes = Counter(d for c, d in alphabet)
    z = len(alphabet)

    def assess(counts):
        total = sum(counts.values())
        p = {
            d: sum(n for (_, label), n in counts.items() if label == d) / total
            for d in sizes
        }
        h = entropy(p.values())
        k = sum(x * log(sizes[d]) for d, x in p.items())
        kl = sum(x * log(x * z / sizes[d]) for d, x in p.items() if x)
        conditional = entropy(n / total for n in counts.values()) - h
        if not (abs(h + k + kl - log(z)) < 1e-12 and conditional <= k + 1e-12):
            raise ValueError("information budget")
        return dict(p=p, H_D=h, K=k, H_C_given_D=conditional, gap=kl)

    return dict(
        joint_size=z,
        multiplicities=dict(sizes),
        fair=assess(alphabet),
        observed=assess(measured),
    )


def read():
    seeds = {}
    records = []
    receipts, data = acquire.paths("fit")
    for seed, (arm, _, (info, tape, _)) in zip(
        acquire.SEEDS, islice(acquire.load("fit"), 32), strict=True
    ):
        if arm != ("random", 0, 0, seed, None) or info["level"] != 0:
            raise ValueError("ordinary L0 archive required")
        rows = list(compare(info, tape))
        records.extend(rows)
        seeds[str(seed)] = dict(
            writes=info["passes"], words_sha256=info["records_sha256"], gates=rows
        )
    counts = Counter(r["seat"] for r in records)
    return dict(
        receipt=packet.digest(receipts),
        archive=packet.digest(data),
        openings=len(seeds),
        writes=sum(v["writes"] for v in seeds.values()),
        count=len(records),
        seats={s: counts[s] for s in "CABD"},
        K_from_C=2 * log(2) * counts["C"] / len(records),
        both=budget(records, lambda c, d: (c, d)),
        receive_at_D=budget(
            records, lambda c, d: (c, "yes" if d == "received" else "no")
        ),
        incoming_at_C=budget(
            records, lambda c, d: ("far" if c == "far" else "near", d)
        ),
        sources=seeds,
    )


if __name__ == "__main__":
    result = read()
    print({k: v for k, v in result.items() if k != "sources"})
    if OUT.exists():
        if result != json.loads(OUT.read_bytes()):
            raise ValueError("comparison changed")
    else:
        OUT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
