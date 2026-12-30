"""Cross-clock precedences from the same signed entries at both contact ends."""

from collections import deque
from fractions import Fraction


F, R, B, P = 62737, 62742, 62832, 63112
CLOCKS = {F: P, R: F, B: F}
WITNESSES = (63116, 63119)


def dates(panel):
    # All three conventions share the receipt ordinals. Dates are in
    # quarters of a period. The last convention bisects the gap still free.
    counts = {u: panel[u][2].count(panel[u][1].index(p) + 3) for u, p in CLOCKS.items()}
    models = [{R: [4*n+phase for n in range(1, counts[R]+1)]}
              for phase in (2, 1, 1)]
    for model in models[1:]:
        model[B] = [4*n+3 for n in range(1, counts[B]+1)]
    for model in models:
        model[F] = []
    near, order, w = panel[F]
    paid = {R: 0, B: 0}
    left = 3
    failures = 0
    for op in w:
        if op < 3 and near[op] in paid:
            u = near[op]
            assert u == (R if paid[R] == paid[B] else B)
            paid[u] += 1
            left = 3 + 2*sum(paid.values())
        elif op == 3 + order.index(P):
            n = len(models[0][F]) + 1
            late = paid[R] >= n
            failures += int(paid[B] != n-1 or paid[R] not in (n-1, n))
            models[0][F].append(4*n)
            models[1][F].append(4*n+2*late)
            edge = 5 + 2*sum(paid.values())
            left = Fraction(left+edge, 2)
            models[2][F].append(left)
    assert paid == {R: counts[R], B: counts[B]}
    return models, failures


def projection(panel):
    """Match FIFO lanes. Propagate the latest strict ancestor on each clock."""
    # The working set consists of one cursor and three counts per book,
    # plus messages issued and still to be heard. No scheduler inputs.
    lanes = {(u, v): deque() for u, (near, _, _) in panel.items()
             for v in near if v in panel}
    cursor = dict.fromkeys(panel, 0)
    latest = dict.fromkeys(panel, (0, 0, 0))
    waiting = {}
    ready = list(panel)
    result = {u: [] for u in CLOCKS}
    while ready:
        u = ready.pop()
        near, order, book = panel[u]
        tick = 3 + order.index(CLOCKS[u]) if u in CLOCKS else None
        i = cursor[u]
        f, r, b = latest[u]
        while i < len(book):
            op = book[i]
            if op < 3:
                v = near[op]
                if v in panel:
                    lane = lanes[u, v]
                    lane.append((f, r, b))
                    if waiting.get(v) is lane:
                        del waiting[v]
                        ready.append(v)
            else:
                lane = lanes.get((order[op-3], u))
                if lane is not None:
                    if not lane:
                        waiting[u] = lane
                        break
                    x, y, z = lane.popleft()
                    f, r, b = max(f, x), max(r, y), max(b, z)
                if op == tick:
                    result[u].append((f, r, b))
                    f, r, b = f + (u == F), r + (u == R), b + (u == B)
            i += 1
        latest[u] = f, r, b
        cursor[u] = i
    assert not waiting and not any(lanes.values())
    assert all(cursor[u] == len(row[2]) for u, row in panel.items())
    return result


def violations(bounds, model):
    return [(u, n, v, k) for u, seq in model.items()
            for n, (date, past) in enumerate(zip(seq, bounds[u], strict=True), 1)
            for v, k in zip(CLOCKS, past, strict=True)
            if k and v in model and model[v][k-1] >= date]
