"""Finite checks for one full negative turn with a free field reset on a single hexagon."""

from collections import deque
from functools import lru_cache
from itertools import accumulate

# a..f follow the ring, g..l point out to the leaves. A dot advances the field.
EDGES = tuple((i, (i + 1) % 6) for i in range(6)) + tuple((i, 6 + i) for i in range(6))
Q = (-3, 1, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0)
TOKENS = tuple(range(12))
# Equal positive stocks and equal uppers are grouped for the lower bound.
START = tuple(Q.index(v) for v in Q)
SHORT = "bab.ce.e..defe"
LOW = "bage.e.ed.d.dibadcia.a.af.f.fkdfcekc.c.cb.b.bgfe"


@lru_cache(None)
def layout(labels):
    """216 times the static work, plus possible exchange increments (S,K)."""
    q = tuple(Q[i] for i in labels)
    p = tuple(accumulate(q[i] + q[i + 6] for i in range(6)))
    static = 6 * sum(x * x for x in p + q[6:]) - sum(p) ** 2
    moves = []
    for i, (x, y) in enumerate(EDGES):
        if labels[x] == labels[y]:
            continue
        other = list(labels)
        other[x], other[y] = labels[y], labels[x]
        shift = q[y] - q[x] if i < 6 else 0
        travel = (int(q[x] == -3) - int(q[y] == -3)) if i < 6 else 0
        moves.append((tuple(other), shift, travel))
    return static, moves


def work(labels, s, b):
    return layout(labels)[0] + (s - b) ** 2 + 5 * b * b


def wait(s, b, reverse=False):
    if reverse:
        previous = s - 2 * b
        if previous % 3:
            return None
        return previous, b + previous // 3
    if s % 3:
        return None
    after = b - s // 3
    return s + 2 * after, after


def waits(s, b, reverse):
    seen = set()
    while (s, b) not in seen:
        seen.add((s, b))
        yield s, b
        nxt = wait(s, b, reverse)
        if nxt is None:
            return
        s, b = nxt


def extend(layer, reverse):
    """An exchange, then every admissible wait. Values are least peak work."""
    result = {}
    for (labels, s, b, j, k), peak in layer.items():
        for changed, d, t in layout(labels)[1]:
            cost = max(peak, work(changed, s + d, b))
            for u, v in waits(s + d, b, reverse):
                key = (changed, u, v, j + d, k + t)
                if key not in result or cost < result[key]:
                    result[key] = cost
    return result


def meet(start):
    front = {(start, 0, 0, 0, 0): 18}
    back = {(start, 0, 0, 18, 6): 18}
    sizes = [[1, 1]]
    joins = []
    for _ in range(5):
        front = extend(front, False)
        joins.append(front.keys() & back.keys())
        back = extend(back, True)
        joins.append(front.keys() & back.keys())
        sizes.append([len(front), len(back)])
    minimum = min((max(front[k], back[k]) for k in joins[-1]), default=None)
    return sizes, [len(row) for row in joins], minimum


def below_threshold():
    """A potential for J−6K on every reachable state strictly below 7/36."""
    home = (START, 0, 0)
    potential = {home: 0}
    todo = deque([home])
    while todo:
        here = todo.popleft()
        labels, s, b = here
        moves = [
            ((changed, s + d, b), d - 6 * t) for changed, d, t in layout(labels)[1]
        ]
        nxt = wait(s, b)
        if nxt is not None:
            moves.append(((labels, *nxt), 0))
        for key, delta in moves:
            if work(*key) >= 42:
                continue
            v = potential[here] + delta
            if key not in potential:
                potential[key] = v
                todo.append(key)
            assert potential[key] == v
    return len(potential)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    print("Grouped colours and uppers", meet(START))
    print("Distinct tokens", meet(TOKENS))
    print("Below peak threshold", below_threshold())
