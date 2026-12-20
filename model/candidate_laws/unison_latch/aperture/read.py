"""Aperture by remote reports, cut entropy by local reports, area by field closes."""

from collections import defaultdict, Counter
import json
from math import log, pi

import numpy as np

from ...unison_loom import reader as field
from ...unison_reply import packet, front
from ..crossing import forecast, ruler
from . import acquire as A


def remote(words, lab):
    """Only the partner's entering load at each specified appointment."""

    def inlet(site, other):
        (k,) = np.flatnonzero(lab[site] == other)
        return int(words[site, k] // 9 % 3)

    return (inlet(10, 11), inlet(13, 12)), inlet(9, 2)


def measure(info, t):
    m = field.layout(info)
    gain = ruler.matched(m, front._words(info)[:2], t["lab"][:2])
    op, lv = ruler.decode(m, gain, t["lo"][:2], t["hi"][:2], t["close"][:2])
    fit, _ = ruler.fit(m, gain, op, lv)

    def area(p):
        return 4 * pi * ruler.lengths(p)["radius"] ** 2

    return [
        area(p) for p in (fit["product_bounds"][1], fit["p"], fit["product_bounds"][0])
    ]


def verify(arm, ref, case):
    i, t, h = case
    base, u, g = ref
    if not any(arm):
        assert i == base
        np.testing.assert_array_equal(h, g)
        for c in t:
            np.testing.assert_array_equal(t[c], u[c])
    np.testing.assert_array_equal(i["initial_loads"], base["initial_loads"])
    np.testing.assert_array_equal(
        field.layout(i).pair[list(A.EDGES)], [[11, 16], [11, 12], [6, 16]]
    )
    np.testing.assert_array_equal(front._words(i)[0], front._words(base)[0])
    np.testing.assert_array_equal(h[0], g[0])
    for c in t:
        np.testing.assert_array_equal(t[c][0], u[c][0])
    for c in ("rate", "lab"):
        np.testing.assert_array_equal(t[c][1], u[c][1])
    for c, d in (("lo", "hi"), ("hi", "lo")):
        expected = u[c][1].copy()
        for edge, flip in zip(A.EDGES, arm, strict=True):
            if flip:
                expected[edge] = u[d][1, edge]
        np.testing.assert_array_equal(t[c][1], expected)


def report():
    ref = forecast.delivery()
    counts = Counter()
    sets = defaultdict(set)
    extended = defaultdict(set)
    records = []
    prior = {}
    differences = []
    for arm, _, r in A.load():
        verify(arm, ref, r)
        i, t, h = r
        w = front._words(i)
        pair, blind = remote(w[1], t["lab"][1])
        d = int(w[1, 6, 0])
        later = int(h[2, 16])
        key = (d, int(w[1, 12, 0]))
        if key in prior:
            arm0, i0, t0, h0 = prior[key]
            if i != i0:
                raise ValueError("different later load history")
            for name in t:
                np.testing.assert_array_equal(t[name][2:], t0[name][2:])
            differences.extend(
                dict(arms=[list(arm0), list(arm)], write=int(k) + 1, home=int(site))
                for k, site in np.argwhere(h[2:] != h0[2:]) + [2, 0]
            )
        else:
            prior[key] = (arm, i, t, h)
        records.append(
            dict(
                arm=list(arm),
                writes=len(h),
                word6=d,
                word12=int(w[1, 12, 0]),
                remote=list(pair),
                blind=blind,
                later16=later,
                area=measure(i, t),
            )
        )
        counts[d] += 1
        sets[d].add(pair)
        extended[d].add((pair, later))
    keys = sorted(counts, reverse=True)
    areas = np.array([v["area"] for v in records])
    p = [counts[k] / len(records) for k in keys]
    entropy = -sum(x * log(x) for x in p)

    def budget(groups):
        d = [len(groups[k]) for k in keys]
        K = sum(x * log(n) for x, n in zip(p, d, strict=True))
        return dict(counts=d, remaining=K, gap=log(sum(d)) - entropy - K)

    span = float(max(areas[:, 2]) - min(areas[:, 0]))
    return dict(
        receipt=packet.digest(A.paths("response")[0]),
        cases=records,
        differences=differences,
        writes=sum(v["writes"] for v in records),
        words=keys,
        probabilities=p,
        entropy=entropy,
        remote=budget(sets),
        extended=budget(extended),
        area_point_spread=float(np.ptp(areas[:, 1])),
        area_span=span,
        min_eta_if_using_whole_shell=log(2) / span,
    )


if __name__ == "__main__":
    data = report()
    (A.HERE / "read.json").write_text(
        json.dumps(data, indent=2, allow_nan=False) + "\n"
    )
    print({k: v for k, v in data.items() if k != "cases"})
