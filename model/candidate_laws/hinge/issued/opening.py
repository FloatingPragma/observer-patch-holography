"""Reproduce the original 221 framed decisions and 640 six-digit words."""

from collections import deque
import json
from pathlib import Path
from random import Random

from .actuator import atlas

REFERENCE = json.loads(
    (Path(__file__).parents[1] / "records" / "reference_20.json").read_text()
)
HOME = tuple(REFERENCE["home_of_screen"])


def digits(i, j, value):
    if abs(value) >= 12**6:
        raise ValueError("Word too long for this experiment")
    for k in reversed(range(6)):
        yield i, j, abs(value) // 12**k % 12, -1 if value < 0 else 1


def opening(seed):
    """Issued seed convention, breadth-first tree and local copies in archive labels."""
    keys = {pair: key for key, (pair, _, _) in atlas()[1].items()}
    neighbours = {i: sorted(j for h, j in keys if h == i) for i in HOME}
    rings = {}
    for c in range(12):
        nxt = {i: j for (i, j), (k, _) in keys.items() if k == c}
        i = min(nxt)
        rings[c] = []
        for _ in range(5):
            rings[c].append((i, nxt[i]))
            i = nxt[i]
        assert i == min(nxt)
    assert json.loads(json.dumps(rings)) == REFERENCE["rings"]
    parent, queue = {0: None}, deque([0])
    while queue:
        c = queue.popleft()
        for d in sorted(keys[e][1] for e in rings[c]):
            if d not in parent:
                parent[d] = c
                queue.append(d)
    signs, counts = {}, [0] * 20

    def assign(i, j, w):
        signs[i, j], signs[j, i] = w, -w
        counts[i] += 1
        counts[j] += 1
        return i, j, 11, w

    def vote(c):
        w = 1
        for i, j in rings[c]:
            w *= signs[i, j]
            yield i, j, 10, w
        return w

    rng = Random(seed)
    for i, j in sorted(keys):
        if i < j:
            yield assign(i, j, rng.choice((-1, 1)))
    reference = REFERENCE["runs"][str(seed)]
    assert all(signs[i, j] == w for i, j, w in reference["opening"])
    for c in reversed(parent):
        ring = rings[c]
        if c:
            k = next(k for k, e in enumerate(ring) if keys[e][1] == parent[c])
            rings[c] = ring[k:] + ring[:k]
        w = yield from vote(c)
        if c:
            i, j = rings[c][0]
            # Both decisions issue one confirmation. Only reversals deposit.
            if w < 0:
                yield assign(i, j, -signs[i, j])
            else:
                yield (i, j, 11, signs[i, j])
        else:
            assert w == 1
    for c in sorted(rings):
        w = yield from vote(c)
        assert w == 1
    assert all(signs[i, j] == w for i, j, w in reference["settled"])
    assert counts == reference["deposits"]
    for i, j in sorted(keys):
        yield i, j, 9, 1
    arrivals = {e: [] for e in keys}
    for t in range(8):
        for i in range(20):
            x = {k: arrivals[k, i][t - 1] if t else counts[i] for k in neighbours[i]}
            for j in neighbours[i]:
                if t == 4:
                    k = min(h for h in neighbours[i] if h != j)
                    copies = 4 if i == min(neighbours[j]) else 2
                    for prior in arrivals[k, i][:copies]:
                        yield from digits(i, j, prior)
                value = signs[i, j] * (2 * sum(x.values()) - 3 * x[j])
                yield from digits(i, j, value)
                arrivals[i, j].append(value)
    assert {f"{i},{j}": v for (i, j), v in arrivals.items()} == reference["sent"]
