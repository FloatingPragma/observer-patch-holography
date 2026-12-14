"""Bound the empty interval behind a first arrival without monitoring the release."""

from hashlib import sha256
from itertools import pairwise
import json
from math import isqrt
from pathlib import Path

from ...research.tie_code import path
from . import open_tail

OUT = Path(__file__).with_suffix(".json")
TARGETS = {2: 1, 6: 3, 7: 5, 8: 4, 16: 6, 32: 9, 64: 16, 128: 30, 256: 58, 446: 101}
ONE = 2**512
UNIT = 10**12


def route(manifest):
    chain, leg = path.path(False)
    holders = chain + [leg]
    ranks = {}
    for name in path.PINS:
        data = json.loads(
            (path.camera.HERE.parents[1] / "row_04" / f"{name}.json").read_bytes()
        )
        assert data["manifest_sha256"] == manifest
        for u, v, rank, *_ in data["gateways"]:
            if rank:
                edge = tuple(sorted((u, v)))
                assert ranks.setdefault(edge, rank) == rank
    priority = [ranks[tuple(sorted(edge))] for edge in pairwise(holders)]
    return holders, priority


def appointments(priority, d):
    # Link j (1 to d) joins positions j-1 and j moving out from 1557806147.
    order = priority[-(d + 9) :]
    assert order[d - 1] < order[d]
    ready = [0] * (d + 10)
    time = [0] * len(order)
    for k in sorted(range(len(order)), key=order.__getitem__):
        time[k] = 1 + max(ready[k], ready[k + 1])
        ready[k] = ready[k + 1] = time[k]
    period = max(time)
    first = [0]
    for visit in reversed(time[:d]):
        first.append(first[-1] + 1 + (visit - first[-1] - 1) % period)
    return period, first


def advance(a, b):
    """Outward-rounded bound on a nested pair of tail probabilities, a <= b."""
    assert 0 <= a <= b <= ONE
    if 2 * a >= b:
        return b
    # ceil(b/2 + sqrt(a*(b-a))) in integer units, no floating point.
    v = 4 * a * (b - a)
    root = isqrt(v)
    return (b + root + (root**2 < v) + 1) // 2


def followers(period, first):
    # On the comparison with the upper removed, q_j(0) = 0 at its first visit.
    # The h-th later visit sees the previous link after that link's h-th visit
    # beyond its own front. Stop independently at the common receiver count.
    q = [ONE] + [0] * (len(first) - 1)
    for h in range(1, (first[-1] - first[1]) // period + 1):
        for j in range(1, len(first)):
            if first[j] + h * period > first[-1]:
                break
            q[j] = advance(q[j], q[j - 1])
    return q


def read():
    raw = open_tail.OUT.read_bytes()
    old = json.loads(raw)
    holders, priority = route(old["manifest"])
    assert holders[-12:] == old["holders"] and priority[-11:] == old["priorities"]
    result = dict(
        manifest=old["manifest"],
        open_tail_sha256=sha256(raw).hexdigest(),
        holders=holders,
        priorities=priority,
        unit=UNIT,
        edge_floor={"N": 18800, "P": 46800},
        edge_unit=10**6,
        releases={},
    )
    for d, gap in TARGETS.items():
        period, first = appointments(priority, d)
        tail = followers(period, first)
        upper = (UNIT * tail[d - gap] + ONE - 1) // ONE
        assert upper < UNIT
        result["releases"][str(d)] = dict(
            receiver=holders[-10 - d],
            companion=holders[-11 - d],
            period=period,
            stop=first[-1],
            gap=gap,
            failure_ceiling=upper,
            # Lower bound in units of 1 / (UNIT * 2**d), per original attempt.
            joint_floor={
                side: value * (UNIT - upper) // result["edge_unit"]
                for side, value in result["edge_floor"].items()
            },
        )
    return result


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2) + "\n")
