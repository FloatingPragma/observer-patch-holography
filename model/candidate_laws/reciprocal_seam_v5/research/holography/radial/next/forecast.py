"""Freeze third-contact predictions without examining either end of any target."""

import argparse
import json
from functools import lru_cache
from hashlib import sha256
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam_v5.cloud import archive
from model.candidate_laws.reciprocal_seam_v5.research.holography.radial.replay import (
    PIN,
)

HERE = Path(__file__).resolve().parent
LEVELS = (1, 2, 3, 4, 8)
BOUND = 8192


def source(root, level):
    campaign = archive.read_verified("campaign.json", PIN)
    plan = archive.read_verified("inputs.json", archive.INPUTS)
    name = f"level{level}"
    pin = campaign["runs"][name]["sha256"]
    doc = archive.read_verified(f"{name}/manifest.json", pin, root)
    assert doc == archive.read_verified(f"{name}/manifest.json", pin)
    files = archive.check(name, doc, plan)
    n = doc["owners"]

    def read(file, dtype):
        path = f"{name}/material/{file}"
        data = (root / path).read_bytes()
        assert len(data) == files[path]["bytes"]
        assert sha256(data).hexdigest() == files[path]["sha256"]
        return np.frombuffer(data, dtype=dtype).reshape(n, -1)

    neighbors = read("neighbors.u32", "<u4")
    back = read("reverse.u8", "u1")
    rows = read("rows.u8", "u1")
    rank = rows[:, 8:14].view("<u2")
    electric = read("electric.i8", "i1")
    return pin, neighbors, back, rows, rank, electric


def next_load(x, y, q, u, received):
    """Prior own and peer input loads, charges and measured change at own end."""
    if x == y:
        assert received == 0
        return [x]
    assert received in (0, u - q)
    if abs(x - y) == 2:
        return [1]
    if q == u:
        return sorted((x, y))
    return [y if received else x]


def alternatives(x, y, delta):
    """A zero current and, if possible, the exchange arm."""
    return sorted({0} | {delta for a in x for b in y if a != b})


def freeze(source_data):
    pin, neighbors, back, rows, rank, electric = source_data

    @lru_cache(None)
    def stops(i):
        return tuple(
            sorted((s for s in range(3) if rank[i, s]), key=lambda s: rank[i, s])
        )

    def opposite(i, s):
        return int(neighbors[i, s]), int(back[i, s])

    panel = []
    for i in range(min(BOUND, len(rank))):
        if len(stops(i)) != 3:
            continue
        s = stops(i)[-1]
        j, t = opposite(i, s)
        if i < j and len(stops(j)) == 3 and stops(j)[-1] == t:
            panel.append((i, s, j, t))
    closed = {(i, s) for i, s, _, _ in panel} | {(j, t) for _, _, j, t in panel}

    def prior(i, s):
        if (i, s) in closed:
            raise ValueError("future reading requested")
        return int(electric[i, s])

    def before(i, s):
        # The stop s and all its successors are excluded.
        return int(electric[i, 5]) + sum(
            prior(i, p) for p in stops(i)[: stops(i).index(s)]
        )

    def endpoint(i):
        # Earlier two signs read by the two peers. Second peer also holds the
        # public load pair from that comparison. No terminal row field is used.
        (a, p), (b, t) = (opposite(i, s) for s in stops(i)[:2])
        q = int(electric[i, 5]) - prior(a, p)
        delta = -prior(b, t)
        assert (b, t) not in closed
        pair = int(rows[b, 4 + t])
        x, y = (pair >> 2) & 3, pair & 3
        possible = next_load(x, y, q, before(b, t), delta)
        return {"before": q + delta, "from": b, "previous": x, "loads": possible}

    @lru_cache(None)
    def first(i):
        return prior(i, stops(i)[0])

    def angular(i):
        # Only genuine stops in the cone. No holding a missing reading at zero.
        near = list(map(int, neighbors[i]))
        far = [int(h) for j in near for h in neighbors[j]]
        if any(len(stops(k)) < 2 for k in near) or any(not stops(k) for k in far):
            return None

        def second(k):
            return first(k) + prior(k, stops(k)[1])

        return [
            second(i),
            sum(map(second, near)),
            first(i),
            sum(map(first, near)),
            sum(map(first, far)),
        ]

    out = []
    for i, s, j, t in panel:
        left, right = endpoint(i), endpoint(j)
        dq = right["before"] - left["before"]
        arms = alternatives(left["loads"], right["loads"], dq)
        x, y = angular(i), angular(j)
        predictors = (
            None
            if x is None or y is None
            else [a + b for a, b in zip(x, y, strict=True)]
        )
        out.append(
            {
                "pair": [i, s, j, t],
                "left": left,
                "right": right,
                "arms": arms,
                "angular": predictors,
            }
        )
    return {"manifest_sha256": pin, "targets": out}


def digest(rows):
    return sha256(
        json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def independent(tables):
    """First five linearly independent angular sums, by level then lower address."""
    from fractions import Fraction

    pivots = {}
    chosen = []
    for level, doc in tables.items():
        for item in doc["targets"]:
            if item["angular"] is None:
                continue
            row = list(map(Fraction, item["angular"]))
            for j, pivot in pivots.items():
                row = [x - row[j] * v for x, v in zip(row, pivot, strict=True)]
            if any(row):
                j = next(i for i, x in enumerate(row) if x)
                pivots[j] = [x / row[j] for x in row]
                chosen.append([level, item["pair"][0]])
            if len(chosen) == 5:
                return chosen
    return chosen


def forecasts(root):
    return {l: freeze(source(root, l)) for l in LEVELS}


def contract(tables):
    fitted = independent({level: t for level, t in tables.items() if level <= 4})
    return {
        "campaign_sha256": PIN,
        "max_lower_exclusive": BOUND,
        "predictors": "c, Adj c, b, Adj b, Adj^2 b summed across the pair",
        "pair_sum_prediction": [1, 0, 0, 0, 0],
        "train": fitted,
        "panels": {
            str(l): {
                "manifest_sha256": t["manifest_sha256"],
                "predictions_sha256": digest(t["targets"]),
                "targets": len(t["targets"]),
                "first": t["targets"][0],
                "independent": independent({l: t}),
            }
            for l, t in tables.items()
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("observations", type=Path)
    parser.add_argument(
        "--export", type=Path, help="write the full predictions to this new file"
    )
    args = parser.parse_args()
    tables = forecasts(args.observations)
    if args.export:
        with args.export.open("x") as f:
            json.dump(tables, f, indent=2)
    print(json.dumps(contract(tables), indent=2))


if __name__ == "__main__":
    main()
