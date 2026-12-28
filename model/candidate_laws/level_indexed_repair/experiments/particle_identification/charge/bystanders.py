"""Keep the scientific flight and collector totals fixed while changing two local payers."""

import argparse
import gzip
from dataclasses import replace
from itertools import product
import json

from acquire import (
    DRAINS,
    HERE,
    PATHS,
    Q,
    RECEIVER,
    SITES,
    ZERO,
    assemble,
    measure,
    physical,
)


def acquire(width):
    groups = []
    guides = set().union(*PATHS)
    outlets = [min(DRAINS), max(DRAINS)]
    for outlet in outlets:
        peers = set(physical.chart(outlet))
        (positive,) = peers & set(Q)
        neutral = min(u for u in peers - guides - set(Q) if not physical.drain(u // 2))
        assert Q[positive] == 1 and positive not in guides
        groups.append([neutral, positive])
    rosters = [{}, {}]
    cases = {}
    for r, tag in product(range(2), repeat=2):
        base, ids, parked = assemble(width, r, False, True)
        mesh = replace(
            base, stock=base.stock.copy(), hand=base.hand.copy(), mask=base.mask.copy()
        )
        parked = set(parked)
        for target, senders in zip(outlets, groups):
            for u in senders:
                parked.add(u)
                mesh.stock[ids[u]] = 1
                mesh.hand[ids[u]] = physical.chart(u).index(target)
        mesh.mask[ids[ZERO]] = tag
        for a, b in [(-1, -1), *product((0, 1), repeat=2)]:
            grants = [] if a < 0 else [groups[0][a], groups[1][b]]
            for mode, science in (
                ("empty", []),
                ("direct", [RECEIVER]),
                ("flight", [ZERO]),
            ):
                rover = physical.Settlement(mesh).advance()
                stages = []
                for grant in (grants, science, [RECEIVER], sorted(SITES)):
                    rover, block = measure(rover, ids, grant, rosters[r])
                    stages.append(block)
                cases[f"{r}/{tag}/{a}/{b}/{mode}"] = stages
    return dict(
        rosters=rosters,
        support=sorted(Q),
        sites=sorted(SITES),
        outlets=sorted(DRAINS),
        paths=PATHS,
        groups=groups,
        targets=outlets,
        parked=sorted(parked),
        cases=cases,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    data = acquire(7)
    assert data == acquire(10)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "bystanders.json.gz"
    if args.record and not out.exists():
        out.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print(data["groups"], len(data["cases"]), "replicated preparations.")
