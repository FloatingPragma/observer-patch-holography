"""Directional one-interval test at 295, using an independent fresh panel."""

from collections import Counter
import json
import numpy as np
from scipy.stats import binomtest, fisher_exact

from ..seat_range import early
from . import read, repeat_run as trials


def trial(a):
    visits = np.take_along_axis(
        a["neighbors"][None, :, :],
        np.argsort(read.r.PERM[a["slots"][:6]], axis=2),
        axis=2,
    )
    w = a["word"]
    # The local mark is fixed before looking at the other seats or winners.
    mark = early.trial(w[4:6, 295], visits[4:6, 295])
    (meeting,) = w[5, 295, visits[5, 295] == 294]
    eligible = bool(w[4, 295, 0] == 68 and (meeting // 27, meeting // 9 % 3) == (1, 2))
    win = bool(a["hi"][1, 0] > a["lo"][1, 0])
    read.check(mark == (eligible and win), "wrong winner")
    short = {"word": w, "lab": visits}
    seat = read.eight.SITES[read.eight.labels(short)[0]]
    read.check((seat in read.EXTERIOR) == (w[4, 295, 0] == 68), "gate")
    if seat in read.EXTERIOR:
        early.cone(
            w[4, :, 2] // 3 % 3, read.r.old.prior.read(read.r.old.KEY)[0]["partners"]
        )
    read.check(seat != 221 or not mark, "fourth seat")
    context = early.timing.relation(short, seat, 1) if mark else "none"
    return seat, int(eligible), int(win), int(mark), context


def report(view=trials.VIEW):
    rows = []
    writes = 0
    for key, setting, a in read.packets(view, trials):
        m, g, axis, sign, j = setting
        seat, eligible, win, mark, context = trial(a)
        rows.append(
            dict(
                key=key,
                size=m,
                volume=g,
                axis=axis,
                sign=sign,
                seat=seat,
                eligible=eligible,
                win=win,
                mark=mark,
                identity=context,
            )
        )
        writes += len(a["word"])

    def group(sub):
        e = sum(t["eligible"] for t in sub)
        y = sum(t["mark"] for t in sub)
        return dict(
            count=len(sub),
            eligible=e,
            marks=y,
            hi_wins=sum(t["win"] for t in sub),
            expected_given_eligible=e / 2,
            fair_two_sided=binomtest(y, e).pvalue if e else None,
        )

    cells = []
    pilot = 0
    for m in range(2):
        for g in range(2):
            params = read.stat(m, g)
            for axis in range(2):
                sub = [
                    t
                    for t in rows
                    if (t["size"], t["volume"], t["axis"]) == (m, g, axis)
                ]
                predicted = []
                for sign in (-1, 1):
                    predicted.append(
                        8
                        * params["q"]
                        * sum(
                            (
                                1
                                + sign
                                * params["d"]
                                * read.polarity(read.EXTERIOR, h, axis)
                            )
                            * chance
                            for h, chance in zip(
                                read.EXTERIOR, early.PILOT, strict=True
                            )
                        )
                    )
                pilot += predicted[0] - predicted[1]
                cells.append(
                    dict(
                        size=m,
                        volume=g,
                        axis=axis,
                        pilot=predicted,
                        minus=group([x for x in sub if x["sign"] == -1]),
                        plus=group([x for x in sub if x["sign"] == 1]),
                    )
                )

    def tail(k):
        return early.tail([(t["minus"][k], t["plus"][k]) for t in cells])

    minus, plus = (group([x for x in rows if x["sign"] == sign]) for sign in (-1, 1))
    table = [[v["marks"], v["eligible"] - v["marks"]] for v in (minus, plus)]
    return dict(
        writes=writes,
        pilot_difference=pilot,
        primary=tail("marks"),
        eligibility=tail("eligible"),
        minus=minus,
        plus=plus,
        last_choice_one_sided=float(fisher_exact(table, alternative="greater").pvalue),
        seat_conditions={
            str(h): group([x for x in rows if x["seat"] == h]) for h in read.EXTERIOR
        },
        identity=dict(Counter(x["identity"] for x in rows if x["mark"])),
        cells=cells,
        trials=rows,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
