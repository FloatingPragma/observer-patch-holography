"""Integer bounds on one terminal ten-holder charge question after an arbitrary delay."""

import json
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path

from . import outward

FILE = Path(__file__).with_suffix(".json")
PLACES = list(combinations(range(10), 6))
SIZE = len(PLACES)
SCALE = 10**12
RADIUS = 96
LAYERS = ((6, 2), (7, 1, 5), (4, 8, 0), (3,))


def patterns(x):
    """Six positive answers in increasing seat order on the registered guide."""
    gaps = [x[k + 1] - x[k] for k in (0, 2, 4)]
    return {
        "three_groups": any(
            all(
                sum(j <= k < j + 3 for k in x) == 2
                for j in (3 * i + int(i >= slot) for i in range(3))
            )
            for slot in range(4)
        ),
        "three_pairs": max(gaps) <= 2 and min(gaps) == 1,
        "apart": max(gaps) >= 3,
        "three_touch": any(x[i + 2] - x[i] == 2 for i in range(4)),
    }


def constraints():
    """Rows C p <= 0 and B p = 0 at a sweep's five cuts. No stationarity."""
    cap, balance = [], []
    for t, layer in enumerate(LAYERS):
        blocks = {}
        for j, x in enumerate(PLACES):
            key = set(x)
            for k in layer:
                if k + 1 in key and k not in key:
                    key.remove(k + 1)
                    key.add(k)
            blocks.setdefault(tuple(sorted(key)), []).append(t * SIZE + j)
        for before in blocks.values():
            after = [j + SIZE for j in before]
            balance.append({j: 1 if j in before else -1 for j in before + after})
            example = PLACES[before[0] % SIZE]
            for k in layer:
                if (k in example) == (k + 1 in example):
                    continue
                for left, right in product((False, True), repeat=2):
                    row = {
                        j: 2 - 7 * int((k in PLACES[j % SIZE]) == left) for j in before
                    }
                    row.update(
                        {j: -7 * int((k in PLACES[j % SIZE]) == right) for j in after}
                    )
                    cap.append(row)
    return cap, balance


def certify(name, weights):
    """Check a lower bound using integer coefficients, then two finite edge errors."""
    caps, balances = constraints()
    if not all(type(x) is int for x in weights) or min(weights[: len(caps)]) < 0:
        raise ValueError("Invalid coefficients for the one-contact inequalities")
    r = [SCALE * int(patterns(x)[name]) for x in PLACES] * 4 + [0] * SIZE
    for w, row in zip(weights, caps + balances, strict=True):
        for i, c in row.items():
            r[i] += w * c
    # The previous sweep has 4/5 or 5/4 of the present weight.
    tail = r[4 * SIZE :]
    first = min(
        20 * a + min(16 * b, 25 * b) for a, b in zip(r[:SIZE], tail, strict=True)
    )
    middle = sum(min(r[j * SIZE : (j + 1) * SIZE]) for j in (1, 2, 3))
    base = Fraction(first + 20 * middle, 20 * SCALE)
    # Pretend a previous sweep with relative weight 4/5 at the first cut.
    # Remove this phantom term and pay the final tail at worst-case cost.
    end = Fraction(4, 5) ** RADIUS
    total = 1 + 8 * (1 - end)
    loss = Fraction(4 * max(tail) - 5 * min(tail), 5 * SCALE) * end / total
    return (base - loss) / 4


def check(record):
    if not (
        record["manifest"] == outward.c.guide.stream.PIN
        and record["homes"] == list(outward.c.guide.PATH)
        and outward.schedule() == LAYERS
        and record["radius"] == RADIUS
        and record["weights"].keys() == patterns(PLACES[0]).keys()
    ):
        raise ValueError("Wrong opening, detector, contact calendar or stopping window")
    return {k: certify(k, w) for k, w in record["weights"].items()}


def discover():
    """Search for weights only. Feasibility, optimality and solver tolerances play no role in check."""
    import numpy as np
    from scipy import sparse
    from scipy.optimize import linprog

    caps, balances = constraints()
    u, v, values = zip(
        *((i, j, c) for i, row in enumerate(caps + balances) for j, c in row.items())
    )
    neg = -sparse.csr_matrix(
        (values, (v, u)), shape=(5 * SIZE, len(caps) + len(balances))
    )
    start = neg[:SIZE]
    tail = neg[-SIZE:]
    b = sparse.vstack([start + tail * 0.8, neg[SIZE:-SIZE], start + tail * 1.25])
    phases = sparse.kron(sparse.eye(4), np.ones((SIZE, 1))).tocsr()
    design = sparse.hstack([b, sparse.vstack([phases, phases[:SIZE]])])
    weights = {}
    for name in patterns(PLACES[0]):
        costs = np.tile([int(patterns(x)[name]) * 10**6 for x in PLACES], 5)
        fit = linprog(
            np.r_[np.zeros(neg.shape[1]), [-1] * 4],
            A_ub=design,
            b_ub=costs,
            bounds=[(0, None)] * len(caps) + [(None, None)] * (len(balances) + 4),
            method="highs",
        )
        if not fit.success:
            raise RuntimeError(fit.message)
        weights[name] = np.rint(fit.x[:-4] * 10**6).astype(np.int64).tolist()
        print(name, float(certify(name, weights[name])), flush=True)
    return {
        "manifest": outward.c.guide.stream.PIN,
        "homes": list(outward.c.guide.PATH),
        "radius": RADIUS,
        "weights": weights,
    }


if __name__ == "__main__":
    import sys

    if sys.argv[1:] == ["--discover"]:
        FILE.write_text(json.dumps(discover(), separators=(",", ":")) + "\n")
    print({k: float(v) for k, v in check(json.loads(FILE.read_text())).items()})
