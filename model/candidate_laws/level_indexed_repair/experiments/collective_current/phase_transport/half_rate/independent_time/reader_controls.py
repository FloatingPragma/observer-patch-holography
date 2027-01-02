"""Compare the two source counts, the receiver priorities and later mark forecasts."""

from collections import Counter
from functools import cache
from itertools import groupby
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
POWER = run_path(str(HERE / "phase_power.py"))
PAIR = POWER["P"]
PASSIVE = run_path(str(HERE / "passive.py"))


def stamps(chart, pages, left, h):
    """Trace the actual signed past. Fail on an unobserved predecessor."""

    @cache
    def past(v, end):
        if v == left:
            return sum(q >= 3 for q in pages[v][:end])
        greatest = 0
        for i, q in enumerate(pages[v][:end]):
            if q < 3:
                continue
            src = chart[v][1][q - 3]
            door = chart[src][0].index(v)
            n = pages[v].count(q, 0, i)
            issue = [j for j, op in enumerate(pages[src]) if op == door][n]
            greatest = max(greatest, past(src, issue))
        return greatest

    ends = [i for i, q in enumerate(pages[h], 1) if q >= 3]
    readings = tuple(past(h, ends[k - 1]) for k in (6, 8))
    past.cache_clear()
    return pages[h][: ends[7]], readings


def controls():
    archive = PAIR["source"]()
    fronts = {
        (level, rev, plan): (z[5], z[7])
        for level, rev, flip, pair, plan, _, _, z in PAIR["load"]()
        if pair == "LM" and not flip and plan.endswith("-")
    }
    for level, rev in PAIR["PANELS"]:
        _, _, rings, chart, _ = PAIR["LAB"]["layout"](level)
        left, h = PAIR["readers"](rings)["LM"]
        group = archive[f"{level}/{int(rev)}"]
        for middle in "fo-":
            cuts = set()
            for mode, expected in zip(
                "-fob",
                ((0, 3), (1, 3), (0, 4), (1, 4))
                if middle == "f"
                else ((0, 2), (1, 1), (0, 4), (1, 4)),
                strict=True,
            ):
                plan = mode + middle + "-"
                pages = PAIR["books"](group, plan, False)
                cut, pair = stamps(chart, pages, left, h)
                cuts.add(cut)
                assert pair == expected
                if mode != "b":
                    assert fronts[level, rev, plan] == pair
            assert len(cuts) == 1


def instructions():
    cuts, visible = {}, {}
    for level, rev, j, flip, plan, z, hcut, _, local, trials in POWER["load"]():
        key = (level, rev, j)
        cuts.setdefault((*key, flip), set()).add(hcut)
        assert len(hcut) == 28 and POWER["answers"](z)[1] == (z[7] == 4)
        assert trials[0][2] == trials[1][2]
        h, w = (65165, 65166) if level == 202 else (1995, 1998)
        chart = layouts(level)[0]
        door = chart[w][0].index(h)
        quiet = bytes.fromhex(local[2])
        assert quiet[10] == door and quiet.count(door, 0, 11) == 2
        order = chart[w][1][::-1] if flip else chart[w][1]
        pair = tuple(order[q - 3] for q in quiet[13:15])
        assert set(pair) == {h, 65161 if level == 202 else 1997}
        visible.setdefault((*key, plan), set()).add(pair[0] == h)
    assert len(cuts) == 24 and all(len(v) == 1 for v in cuts.values())
    assert len(visible) == 36 and all(v == {True, False} for v in visible.values())


@cache
def layouts(level, flip=False):
    return PASSIVE["layout"](level, flip)


def late():
    for panel, raw in PASSIVE["load"]().items():
        level, _, flip = map(int, panel.split("/"))
        chart, at = layouts(level, bool(flip))
        u, c, p, s, x = [at[k] for k in (2034, 2039, 2045, 1941, 2036)]
        tally = Counter()
        for books in PASSIVE["trials"](raw):
            idx = [i for i, q in enumerate(books[x]) if q % 8 >= 3]
            a, b = (idx[k] == idx[k - 1] + 1 for k in (14, 17))
            words = ("1010", "0101") if a == b else (("0011",) if a else ("1100",))
            pay = []
            for inc, ops in groupby(books[u], lambda q: q % 8 >= 3):
                if inc:
                    peers = [chart[u][1][q % 8 - 3] for q in ops]
                    pay.extend((v, str(int(c in peers))) for v in peers if v in (p, s))
            for j in (9, 11) if level == 202 else (9,):
                obs = pay[2 * j - 2 : 2 * j + 2]
                assert [v for v, _ in obs] == [p, s, p, s]
                bits = "".join(b for _, b in obs)
                tally[j, "slow"] += a != b
                tally[j, "hit"] += bits in words
                tally[j, "slow hit"] += a != b and bits in words
                tally[j, "baseline"] += bits in ("1010", "0101")

        def score(j):
            return tuple(tally[j, t] for t in ("slow", "hit", "slow hit", "baseline"))

        assert score(9) == ((5, 96, 5, 91) if level == 202 else (5, 86, 0, 91))
        if level == 202:
            assert score(11) == (5, 80, 2, 78)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    controls()
    instructions()
    late()
    print(
        "36 source settings, 36 priority pairs and six panels of late forecasts verified."
    )
