"""Certified outer reach of incident offers on the clock comparisons."""

import json
from functools import lru_cache

from ..seat_radar import read as radar
from ..signal_clock import support
from . import clock

SPANS = {
    "1963001": [(271, 3, 5), (969, 9, 12)],
    "1973001": [(1194, 20, 22), (1194, 19, 22)],
}


def selected(key):
    head, lab, n = radar.packet(key)
    _, cohort = radar.select(head, lab, n)
    bins = radar.brackets(head, lab)
    values = {
        (item["origin"], item["start"][0], item["end"][0]): item
        for item in radar.spans(cohort, bins)
    }
    return [values[z] for z in SPANS[key]]


def read(key):
    h, tape, sign = clock.read(key)
    data = dict(
        words=clock.sphere._codes(h).reshape(len(h["faces"]), -1, 3).transpose(1, 0, 2),
        labels=tape["lab"],
        sign=sign,
    )
    coins = dict(enumerate(tape["lo"] > tape["hi"], 1))

    @lru_cache(None)
    def test(a, t, b, u):
        history = []
        ctrl = h["neighbors"][a][0]
        if not 1 <= t < u:
            raise ValueError("ordered closes required")
        for k, m in support.support(h, data, coins, t + 1, a, u):
            if k == t + 1 and not m["roots"][ctrl]:
                raise ValueError("no local control")
            history.append(
                [
                    k,
                    bool(m["roots"][b]),
                    bool(m["readings"][b]),
                    int(m["roots"].sum()),
                    int(m["vacancies"]),
                    int(m["doubles"]),
                ]
            )
        return dict(
            query=[a, t, b, u],
            control=ctrl,
            excluded=not history[-1][1],
            history=history,
        )

    cases = []
    for row in selected(key):
        i, x, p, f = row["start"]
        j, y, P, F = row["end"]
        queries = dict(lower_p=test(0, p, x, i), upper_f=test(y, j, 0, F))
        for k in range(3):
            if P + k < j:
                queries[f"past_{k}"] = test(0, P + k, y, j)
            if f - k > i:
                queries[f"future_{k}"] = test(x, i, 0, f - k)
        cases.append(dict(span=row, queries=queries))
    return cases


if __name__ == "__main__":
    print(json.dumps({key: read(key) for key in SPANS}, indent=1))
