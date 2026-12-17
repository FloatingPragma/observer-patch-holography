"""Clock restrictions from terminal records. No initial distance, launch epoch or relay clock."""

import json
from fractions import Fraction as F

from mpmath.ctx_iv import MPIntervalContext

from . import pulses as p


def read(series):
    lags = {}
    gaps = []
    for row in series:
        pair = row["pair"]
        lag = p.first(row["loads"])
        assert lag == len(row["loads"]) - 1
        gap = abs(row["loads"][-1][0] - row["loads"][-1][1])
        assert gap > 1_000_000_000
        assert lag == lags.setdefault(pair, lag)
        gaps.append(gap)
    return lags, min(gaps)


def compare(panel):
    a, b = panel["trials"]
    x, g = read(a)
    y, h = read(b)
    cycle = ["LC", "CR", "RL"]
    menu = panel["shifts"]
    report = {
        "lags": [x, y],
        "cycle_sums": [sum(t[k] for k in cycle) for t in (x, y)],
        "minimum_change": min(g, h),
    }
    if all(len(s) == 1 for s in menu.values()):
        shift = {i: v[0] for i, v in menu.items()}
        for earlier, later in zip(a, b, strict=True):
            i, j = earlier["pair"]
            assert later["pair"] == i + j
            assert later["launch"] == earlier["launch"] + shift[i]
            assert y[i + j] == x[i + j] + shift[j] - shift[i]
            assert earlier["loads"][-1] == later["loads"][-1]
        report.update(held_hits=len(a))
    return report


def limit(early, late, pause, pct=0):
    """Enclose the positive nonzero root. The left-hand side wins above the root."""
    iv = MPIntervalContext()
    iv.dps = 45
    spread = iv.mpf(pct) / 100

    def side(k):
        h = iv.mpf(k) / 10**12
        x = h * (1 - spread)
        y = h * (1 + spread)
        gap = 1 - iv.exp(-x * early) - iv.exp(-x * pause) * (1 - iv.exp(-y * late))
        assert gap > 0 or gap < 0
        return gap > 0

    a, b = 1, 10**10
    assert not side(a) and side(b)
    while b > a + 1:
        c = (a + b) // 2
        if side(c):
            b = c
        else:
            a = c
    return [a, b]


def witness(rows):
    """Check all timed comparisons, both h=0 and h=1/10,000, using rational bounds."""
    offset = {"L": F(0), "C": F(1, 10), "R": F(14, 10)}
    dist = {"CL": F(3, 2), "CR": F(3, 2), "LR": F(285, 100)}
    assert 2 * max(dist.values()) < sum(dist.values())
    gaps = []
    for row in rows:
        i, j = row["pair"]
        a = row["launch"] - p.EARLY
        t = a + offset[i]
        s = a + offset[j] + p.first(row["loads"])
        d = dist["".join(sorted(i + j))]
        assert t >= 0 and s > t
        # On [t,s], 1-s/10000 <= exp(-h*u) <= 1.
        gaps.extend([d - (s - 1 - t), (s - t) * (1 - s / 10000) - d])
    assert min(gaps) > 0
    return {
        "offsets": {i: str(v) for i, v in offset.items()},
        "distances": {i: str(v) for i, v in dist.items()},
        "minimum_slack": str(min(gaps)),
        "fits_h_from_zero_through": "1/10000",
    }


def derive(data):
    post = data["panels"]["after_right"]
    good = compare(post)
    raw = compare(data["panels"]["after_both"])
    assert raw["cycle_sums"][0] != raw["cycle_sums"][1]
    assert good["cycle_sums"][0] == good["cycle_sums"][1]
    rows = post["trials"][0]
    lookup = {(r["pair"], r["launch"]): p.first(r["loads"]) for r in rows}
    out = {}
    for source in "LC":
        pair = source + "R"
        start = p.EARLY
        last = start + p.REPEAT
        miss = start + lookup[pair, start] - 1
        hit = last + lookup[pair, last]
        early = miss + lookup[pair[::-1], miss] - 1 - start
        late = hit + lookup[pair[::-1], hit] - last
        assert 0 < early < late < p.REPEAT
        out[source] = {
            "early_misses": [start, miss, start + early],
            "late_hits": [last, hit, last + late],
            "nondecreasing_ratio_less_than": str(F(late, early)),
            "h_limit_times_1e12": limit(early, late, p.REPEAT),
            "h_limit_with_one_percent_times_1e12": limit(early, late, p.REPEAT, 1),
        }
    for pair in ("LC", "CL"):
        assert lookup[pair, p.EARLY] == lookup[pair, p.EARLY + p.REPEAT] == 2
    return {
        "manifest": data["manifest"],
        "right": good,
        "control": raw,
        "required_period_ratio_lt": str(F(p.REPEAT + 1, p.REPEAT)),
        "conditional": out,
        "same_triangle": witness(rows),
    }


if __name__ == "__main__":
    p.dump("bounds.json", derive(json.loads((p.HERE / "pulses.json").read_text())))
