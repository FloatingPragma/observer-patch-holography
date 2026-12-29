"""Enumerate initial-door assignments. A revisited door has a known successor."""

from collections import Counter, deque
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
GEOM = run_path(str(HERE.parents[3] / "levels.py"))
SOURCE = 158


def chart(level, radius):
    doors, depths = {}, {SOURCE: 0}
    queue = deque([SOURCE])
    while queue:
        u = queue.popleft()
        if depths[u] >= radius:
            continue
        doors[u] = tuple(GEOM["door"](level, u, k)[0] for k in range(3))
        for v in doors[u]:
            if v not in depths:
                depths[v] = depths[u] + 1
                queue.append(v)
    return doors, depths


def cases(doors, depths, drains, radius, limit, memory=True):
    """Yield terminal prefixes and the independent draws that specify each one."""
    hands, choices = {}, []

    def walk(u, t):
        if u in drains or depths[u] == radius or t + radius - depths[u] > limit:
            yield tuple(choices), u, t
            return
        saved = hands.get(u) if memory else None
        for k in range(3) if saved is None else (saved,):
            if saved is None:
                choices.append((u, k))
            if memory:
                hands[u] = (k + 1) % 3
            yield from walk(doors[u][k], t + 1)
            if saved is None:
                choices.pop()
        if memory:
            if saved is None:
                del hands[u]
            else:
                hands[u] = saved

    yield from walk(SOURCE, 0)


def distribution(doors, depths, drains, radius, limit, memory):
    weights = Counter()
    outcomes = Counter()
    denominator = 3**limit
    for choices, u, t in cases(doors, depths, drains, radius, limit, memory):
        weight = 3 ** (limit - len(choices))
        hit = u not in drains and depths[u] == radius
        weights[t if hit else None] += weight
        if hit and t == radius:
            outcomes[u] += weight
    assert sum(weights.values()) == denominator
    return {t: Fraction(k, denominator) for t, k in weights.items()}, outcomes
