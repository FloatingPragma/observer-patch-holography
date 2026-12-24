"""Which settled Spindle transactions are lost by a parity and reversal reader?"""

import argparse
import json
from pathlib import Path

from ...chime import sphere
from ...unison import observer
from ...unison.candidate import appointments
from .. import law

# Selected on opening loads and appointments. See OPENING.md.
SEEDS = (33200, 88975, 466426, 377, 410428)
TWO_PAIRS = (4108, 12517, 50957, 174366)


def reach(info):
    """Overestimate the positions of one vacancy and one double, ignoring removal."""
    loads = info["initial_loads"]
    cones = [{loads.index(kind)} for kind in (0, 2)]
    for edge in appointments(info)[1]:
        for cone in cones:
            if not cone.isdisjoint(edge):
                cone.update(edge)
    return [sorted(cone) for cone in cones]


def read(info):
    """Read one delivery, counting each comparison at its lower address."""
    sphere.verify(info)
    if info["level"] != 0 or not info["passes"]:
        raise ValueError("need an active level-0 delivery")
    opening = info["initial_loads"]
    if [opening.count(i) for i in range(3)] != [1, 18, 1]:
        raise ValueError("unexpected preparation")
    odd = reversals = 0
    strict = []
    initial = {}
    for i in range(len(opening)):
        for count, j, _, a, b, x, y, _ in sphere.events(info, i):
            if i > j:
                continue
            spare = (a + b) % 2
            odd += spare
            reversals += int(spare and x == b)
            if abs(a - b) == 2:
                strict.append([i, j, count])
            if count == 1 and (i, j) in ((0, 1), (10, 11)) and info["partners"][j][0] == i:
                initial[f"{i}-{j}"] = [a, b, x, y]
    return dict(pair=[opening.index(0), opening.index(2)], reach=reach(info),
                region=[opening[i] for i in (0, 1, 4, 6)], first=initial,
                passes=info["passes"], odd=odd, reversals=reversals, strict=strict,
                records_sha256=info["records_sha256"])


def read_two_pairs(info):
    """Orient the two strict transfers by increasing lower endpoint address."""
    sphere.verify(info)
    loads = info["initial_loads"]
    if info["level"] != 0 or info["passes"] != 1 or loads.count(1) != 16:
        raise ValueError("need two strict pairs and a first-pass stop")
    transfers = []
    for i in range(len(loads)):
        for count, j, peer, a, b, x, y, change in sphere.events(info, i):
            if i > j:
                continue
            if (x, y) != (1, 1):
                raise ValueError("expected two singles after each contact")
            if change:
                if count != 1 or peer != 1:
                    raise ValueError("both endpoints must meet first")
                transfers.append([i, j, change])
    if len(transfers) != 2:
        raise ValueError("expected two strict contacts")
    return dict(transfers=transfers, records_sha256=info["records_sha256"])


def run(seed, collider=None, reader=read):
    records = law.settle(0, seed, collider)
    deliveries = [observer.delivered(*records, who, corner_bundle=True) for who in (0, 19)]
    (a, _, _, left), (b, _, _, right) = deliveries
    result = reader(a)
    if result != reader(b) or left["active_sha256"] != right["active_sha256"]:
        raise ValueError("receivers disagree")
    return dict(seed=seed, reading=result, receipts=[left, right])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collider", type=Path)
    parser.add_argument("--two-pairs", action="store_true")
    args = parser.parse_args()
    seeds, reader = (TWO_PAIRS, read_two_pairs) if args.two_pairs else (SEEDS, read)
    print(json.dumps([run(s, args.collider, reader) for s in seeds], indent=2))
