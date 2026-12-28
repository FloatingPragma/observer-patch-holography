"""Read signed ternary inventory changes using only local probe-era issues."""

from collections import deque
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from verify import inventory as inventory, signed  # noqa: E402

PROBE = 26


def radius(doors, reporters):
    distance = {PROBE: 0}
    queue = deque([PROBE])
    while queue:
        u = queue.popleft()
        for v in doors[u]:
            if v < len(doors) and v not in distance:
                distance[v] = distance[u] + 1
                queue.append(v)
    assert set(distance) == set(range(len(doors))) and reporters
    assert any(len(doors) in doors[u] for u in distance)
    assert all(u in doors[v] for u in distance for v in doors[u] if v < len(doors))
    return max(distance[u] for u in reporters)


def support(offsets):
    return {u for u, row in enumerate(offsets) if len(set(row)) > 1}


def reports(train, reporters, first):
    """Local observers see only their paid issues inside marked probe windows."""
    local = {}
    for flight in train:
        for u in reporters:
            for word in bytes.fromhex(flight[u]):
                side = word % 8
                if side < 3 and (not first or u not in local):
                    local[u] = side
    return local


def measure(before, after, offsets):
    """Only side reports and fixed offsets cross the meter's input boundary."""
    reporters = support(offsets)
    missing = sorted(reporters - (before.keys() & after.keys()))
    if missing:
        return {"sign": None, "missing": missing}
    residue = sum(
        offsets[u][after[u]] - offsets[u][(before[u] + 1) % 3] for u in reporters
    )
    return {"sign": signed(residue), "missing": []}
