"""Test a pairwise cut representation of the recorded sweep's signal alphabet."""

from collections import Counter
from itertools import combinations
import json
from math import fsum, log2

import numpy as np

from ...unison_reply import packet
from ..echo import clock
from . import bearing, bearing_runs as runs

BLOCKS = dict(A=bearing.CHANNELS["local"], B=[6, 18], C=[4, 16], D=[1, 13])
SETS = ["".join(s) for k in range(1, 5) for s in combinations(BLOCKS, k)]
WITNESS = dict(A=1, BC=1, BD=1, CD=1, ABC=-1, ABD=-1, ACD=-1, BCD=-2, ABCD=2)
TOL = 1e-8


def sweep():
    entries = json.loads(runs.BOOK.read_bytes())["cases"]
    readings = []
    for name, (info, tape, hands) in runs.load():
        if not name.startswith("sweep-"):
            continue
        if (
            clock.commitment(info, tape, hands)
            != entries[name]["seals"][14]["active_sha256"]
        ):
            raise ValueError("receiver 14")
        readings.append(bearing.read(tape))
    if len(readings) != 48:
        raise ValueError("incomplete sweep")
    return np.array(readings)


def partitions(readings):
    masks = {}
    gaps = {}
    for key, cols in BLOCKS.items():
        x = readings[:, :, cols].reshape(len(readings), -1)
        delta = np.max(abs(x[:, None] - x[None, :]), axis=-1)
        if not np.isfinite(delta).all():
            raise ValueError("invalid meter")
        masks[key] = same = delta <= TOL
        # Verify the threshold relation is an equivalence even at its edges.
        if not np.array_equal(same, same[same.argmax(axis=1)]):
            raise ValueError("inconsistent threshold")
        gaps[key] = dict(
            within=float(delta[same].max()), between=float(delta[~same].min())
        )
    groups = {}
    for label in SETS:
        same = np.logical_and.reduce([masks[b] for b in label])
        counts = Counter(same.argmax(axis=1).tolist())
        sizes = Counter(counts.values())
        entropy = fsum(n / len(same) * log2(len(same) / n) for n in counts.values())
        groups[label] = dict(
            classes=len(counts),
            sizes={str(k): v for k, v in sorted(sizes.items())},
            bits=entropy,
        )
    return groups, gaps


def triples(values):
    def interaction(a, b, c):
        return fsum(
            (
                values[a],
                values[b],
                values[c],
                -values["".join(sorted(a + b))],
                -values["".join(sorted(a + c))],
                -values["".join(sorted(b + c))],
                values["".join(sorted(a + b + c))],
            )
        )

    answers = {s: interaction(*s) for s in SETS if len(s) == 3}
    for ab in SETS:
        if len(ab) == 2:
            c, d = sorted(set(BLOCKS) - set(ab))
            answers[f"{ab}|{c}|{d}"] = interaction(ab, c, d)
    return answers


def cut(weights):
    # O is always outside the evaluated block. No minimization over hidden nodes.
    return {
        s: fsum(w for (a, b), w in weights.items() if (a in s) != (b in s))
        for s in SETS
    }


def certificate(values):
    return fsum(k * values[s] for s, k in WITNESS.items())


def report():
    groups, gaps = partitions(sweep())
    h = {k: g["bits"] for k, g in groups.items()}
    gap = certificate(h)
    lower = abs(gap) / sum(map(abs, WITNESS.values()))
    # Construct a positive pairwise graph attaining the dual bound on this table.
    u = (h["A"] + lower) / 6
    beta = (h["ABCD"] + lower) / 3 - u
    v = (h["BC"] - lower) / 2 - beta - u
    weights = dict(
        AO=3 * u - 2 * lower,
        BO=beta,
        CO=beta,
        DO=beta,
        AB=u,
        AC=u,
        AD=u,
        BC=v,
        BD=v,
        CD=v,
    )
    control = cut(weights)
    err = max(abs(h[k] - control[k]) for k in SETS)
    if min(weights.values()) < 0 or abs(err - lower) > 1e-12:
        raise ValueError("invalid upper bound")
    return dict(
        receipt=packet.digest(runs.BOOK),
        runs=48,
        tolerance=TOL,
        gaps=gaps,
        unions=groups,
        interaction_bits=triples(h),
        witness_bits=gap,
        lower_bits=lower,
        control=dict(
            weights=weights,
            witness_bits=certificate(control),
            interaction_bits=triples(control),
            upper_bits=err,
        ),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
