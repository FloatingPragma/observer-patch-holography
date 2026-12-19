"""Compare the timing of a local transfer with the ruler of four exterior seats."""

from collections import Counter
from fractions import Fraction as F
import json

import numpy as np

from ..seat_stock import eight as e, refresh_run

SEATS = e.OUTER
check = e.check


def timing(words, partners, port=294):
    """Home 295 only. None is inside. Zero means no arrival by the end."""
    check(partners[4, 0] == 294, "gate")
    if words[4, 0] == 70:
        return None
    check(words[4, 0] == 68, "not an exterior launch")
    pick = words[5:] == 52
    if port is not None:
        pick &= partners[5:] == port
    rows = np.flatnonzero(pick.any(1))
    return int(rows[0] + 1) if len(rows) else 0


def relation(p, start, delay):
    """Agreement audit. Stop tracing at first like encounter or cancellation."""
    if not delay:
        return "none"
    target = 4 + delay
    w, lab = p["word"], p["lab"]
    h = start
    for t in range(5, target + 1):
        k = 0
        while k < 3:
            a, b, x = (int(w[t, h, k]) // z % 3 for z in (27, 9, 3))
            check(a == 2, "lost custody")
            if b == 0:
                return "cancelled"
            if b == 2:
                return "like"
            if x == 1:
                old, h = h, int(lab[t, h, k])
                (k,) = np.flatnonzero(lab[t, h] == old)
                check(w[t, h, k] == 52, "transfer")
                if (t, old, h) == (target, 294, 295):
                    return "identified"
            k += 1
    return "other"


def hypothesis(p, seat, ballot):
    """Check local hypotheses for support and the zero in the fourth row."""
    loads = p["word"][4, :, 2] // 3 % 3
    links = {h: tuple(ballot[h]) for h in (294, 295, 300, 213, 293)}
    check(links[294] == (295, 213, 300) and links[295] == (293, 294, 292), "ballot")
    for h in (294, 295, 300, 213, 293):
        for j in (*links[h], h):
            check(loads[j] == 1 + int(j == seat), "neighbours")
    if seat == 221:
        check(
            p["lab"][5, 294, 0] == 295 and p["word"][5, 294, 0] // 27 == 1,
            "gate changed",
        )
    check(int(loads.sum()) == 302 and np.count_nonzero(loads == 0) >= 18, "vacancies")


def ratio(rows, t):
    """Information about shifting mass from 221 to 294 relative to seeing the seat."""

    def term(row):
        a, _, _, b = row
        return (a - b) ** 2 / (sum(row) + t * (a - b))

    return (1 - t * t) * sum(map(term, rows)) / 2


def gap(row, t):
    a, _, _, b = row
    total = sum(row)
    z = (a - b) / total
    return total * t**2 * z**2 * (1 - z**2) / (2 * (1 - t**2 * z**2))


def measure(rows):
    rows = [row for row in rows if sum(row)]
    t = F(1, 2)
    lo, mid, hi = [ratio(rows, v) for v in (-t, F(0), t)]
    delta = mid - (lo + hi) / 2
    check(sum(gap(row, t) for row in rows) == delta, "identity")
    return dict(ratios=list(map(float, (lo, mid, hi))), gap=float(delta))


def panel(experiment):
    ballot = e.r.prior.read(e.r.KEY)[0]["partners"]
    ids = Counter()
    events = []
    times = [Counter() for _ in SEATS]
    early = [0] * 4
    for index, p in e.packets(experiment.VIEW, experiment):
        words, lab = p["word"][:, 295], p["lab"][:, 295]
        d = timing(words, lab)
        any_d = timing(words, lab, None)
        i = e.labels(p)[0] - 4
        check((d is None) == (i < 0), "gate")
        if i < 0:
            continue
        seat = SEATS[i]
        hypothesis(p, seat, ballot)
        kind = relation(p, seat, d)
        if d == 1:
            check(kind == "identified" and seat != 221, "first receipt")
        ids[kind] += 1
        early[i] += int(any_d == 1)
        times[i][d] += 1
        events.append([index, seat, d, any_d, kind])
    values = sorted(set().union(*times))
    cols = [k.total() for k in times]
    bins = [[k[v] for k in times] for v in values]
    chan = [[F(n, z) for n, z in zip(row, cols, strict=True)] for row in bins]
    costs = [F(k[1], k.total()) for k in times]
    return dict(
        counts=cols,
        labels=values,
        by_label=bins,
        any_port_next=early,
        custody=dict(ids),
        all_times=measure(chan),
        next_bin=measure([costs, [1 - v for v in costs]]),
        next_contribution=str(gap(costs, F(1, 2))) if sum(costs) else "0",
        events=events,
    )


def report():
    return dict(
        seats=SEATS,
        columns=[
            "setting",
            "seat",
            "delay_from_294",
            "delay_any_port",
            "identity_from_294",
        ],
        fixed=panel(e.r),
        fresh=panel(refresh_run),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
