"""Forecast every subsequent meeting from the first observed cycle."""

from collections import Counter
import math
from .meters import require


def trajectory(graph, x, y, a, b, maxsteps):
    # General sequence indexed by signed net transfer. Every extension uses
    # only cyclic neighbour order. No hidden turn, live hit or future clock.
    seq = {0: x, 1: y}
    high, low = 1, 0
    pos = 0
    for j in range(1, maxsteps + 1):
        turn = j % (a + b)
        pos += 1 if 1 <= turn <= a else -1
        if pos > high:
            choices = graph[seq[high]]
            seq[pos] = choices[
                (choices.index(seq[high - 1]) + (1 if high % 2 else -1)) % 3
            ]
            high += 1
        if pos < low:
            choices = graph[seq[low]]
            seq[pos] = choices[
                (choices.index(seq[low + 1]) + (1 if low % 2 == 0 else -1)) % 3
            ]
            low -= 1
        yield seq[pos], turn == a, turn == 0


def track(data, *, edges=True):
    graph, ranges, meetings, movements, starts, end = data
    total = Counter()
    outcomes = []
    for t, x in starts:
        total["born"] += 1
        if meetings[t, x][0] != 1:
            total["birth_cut"] += 1
            continue
        trace = [x]
        curr = x
        short = None
        period = None
        closed = []
        prediction = None
        t0 = t
        for tm in range(t, end):
            if prediction is not None:
                exact, u, v = next(prediction)
                total["offered"] += 1
            choices = movements.get((tm, curr), {})
            require(sum(choices.values()) == 1, "no continuation")
            nxt = next(iter(choices))
            if edges and movements.get((tm, nxt), {}).get(curr):
                total["crossed"] += 1
                break
            if prediction is not None:
                require(exact == nxt, "wrong landing")
            count, mark, done = meetings[tm + 1, nxt]
            if count != 1:
                total["encounter"] += 1
                break
            if prediction is not None:
                require((u, v) == (mark, done), "wrong blink")
                total["tested"] += 1
                total["new_homes"] += int(nxt not in trace)
            curr = nxt
            trace.append(curr)
            if mark and short is None:
                short = tm + 1 - t0
            if done:
                if period is None:
                    period = tm + 1 - t0
                    a, b = short, period - short
                    forecast = trajectory(graph, x, trace[1], a, b, end - t0)
                    for j in range(period):
                        next(forecast)
                    prediction = forecast
                    total["period"] += 1
                closed.append(curr)
        else:
            total["stop"] += 1
        if not period:
            continue
        k = len(closed)
        d = abs(a - b)
        leg = [int(ranges[i, j]) for i, j in zip([x] + closed, closed)]
        net = [int(ranges[x, j]) for j in closed]
        require(all(l <= d for l in leg), "impossible echo")
        total["repeat"] += int(k >= 2)
        total["mobile"] += int(d > 0)
        total["mobile_repeat"] += int(k >= 2 and d > 0)
        total["mobile_two_ranges"] += int(
            k >= 2 and d > 0 and leg[:2] == [d, d] and net[1] == 2 * d
        )
        total["mobile_three_ranges"] += int(
            k >= 3 and d > 0 and leg[:3] == [d] * 3 and net[2] == 3 * d
        )
        total["mobile_not_square"] += int(d > 0 and math.isqrt(a * b) ** 2 != a * b)
        total["range_fail"] += int(leg[0] != d)
        total["later_range_fail"] += sum(l != d for l in leg[1:])
        total["later_cycles"] += k - 1
        total["different_intervals"] += int(len(set(leg)) > 1)
        total["net_fail"] += int(any(l != (i + 1) * d for i, l in enumerate(net)))
        outcomes.append(dict(start=[t, x], a=a, b=b, ends=closed, leg=leg, net=net))
    return total, outcomes
