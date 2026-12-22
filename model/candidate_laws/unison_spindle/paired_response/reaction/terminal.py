"""Limit a proposed rule using the last appointments in delivered histories."""

import argparse
import json
import math
from pathlib import Path

from .. import work_packets
from ..read import delivery
from ..work import QUIET


def failure_floor(price):
    """Minimum probability of an extreme output at an equal-total contact."""
    if not math.isfinite(price) or price < 0:
        raise ValueError("A finite nonnegative price is required")
    return min(0.5, math.exp(-1 / 3 - 2 * price))


def bound(last, excess, budget, price=0.0):
    """Union bound for a fresh run, given a fixed opening and appointment order."""
    if min(last, excess, budget) < 0:
        raise ValueError("Invalid count")
    return min(1.0, budget * (1 - failure_floor(price)) ** max(0, last - excess))


def count(info):
    ballot = info["ballots"]
    peers = info["partners"]
    final = [p[-1] for p in peers]
    if final != [min(adj, key=ballot.__getitem__) for adj in info["neighbors"]]:
        raise ValueError("Last appointments disagree with ballots")
    joins = sum(i < j and final[j] == i for i, j in enumerate(final))
    load = info["initial_loads"]
    return dict(last=joins, excess=abs(sum(load) - len(load)), writes=info["passes"])


def read(root):
    ledger = json.loads((root / "manifest.json").read_bytes())
    rows = {}
    for level, seed in QUIET:
        results = []
        for hand in ("spindle", "loom"):
            name = f"L{level}-{seed}-{hand}-work"
            info, _, _ = delivery(
                root / "records" / name,
                ledger[name],
                level,
                seed,
                receive=work_packets.receive,
            )
            results.append(count(info))
        if results[0] != results[1]:
            raise ValueError("Different terminal counts")
        rows[f"L{level}-{seed}"] = results[0]
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    rows = read(args.root)
    args.output.write_text(json.dumps(rows, indent=2) + "\n", encoding="utf-8")
    for key, row in rows.items():
        r, d, t = row.values()
        print(key, r, d, t, bound(r, d, 10000))
