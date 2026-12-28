"""Here and at the neighbours, compare equal totals at one, two and three grants."""

import argparse
import gzip
from itertools import product
import json
from dataclasses import replace

from acquire import (
    DRAINS,
    HERE,
    PATHS,
    Q,
    RECEIVER,
    SITES,
    assemble,
    measure,
    physical,
)


def acquire(width):
    rosters = [{}, {}]
    cases = {}
    for r, donor, tag in product(range(2), [PATHS[1][0], PATHS[2][0]], range(2)):
        base, ids, parked = assemble(width, r, False)
        mask = base.mask.copy()
        mask[ids[donor]] = tag
        mesh = replace(base, mask=mask)
        h = int(mesh.hand[ids[donor]])
        neighbours = [physical.chart(donor)[(h + i) % 3] for i in range(3)]
        assert set(neighbours) <= parked and set(neighbours).isdisjoint(Q)
        for n in [3] if tag else [1, 2, 3]:
            for label, grants in (("here", [donor] * n), ("there", neighbours[:n])):
                bank = physical.Settlement(mesh).advance()
                events = []
                for grant in (grants, [RECEIVER], sorted(SITES)):
                    bank, block = measure(bank, ids, grant, rosters[r])
                    events.append(block)
                cases[f"{r}/{donor}/{tag}/{n}/{label}"] = events
    return dict(
        rosters=rosters,
        support=sorted(Q),
        sites=sorted(SITES),
        outlets=sorted(DRAINS),
        paths=PATHS,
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
    out = HERE / "turn.json.gz"
    if args.record and not out.exists():
        out.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print(len(data["cases"]), "replicated preparations.")
