"""Cross-date two actual O receipts with K's paid issues, returns and local credits."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CLOCK = run_path(str(HERE.parents[1] / "observer_clock/read.py"))
load = CLOCK["READER"]["load"]


def measure(panel, guide, occupied, variant):
    chart = panel["roster"]
    study = panel["trials"][guide][occupied]
    o = study["drivers"][-1]
    k = study["clocks"][str(o)]
    (y,) = [j for j in chart[str(o)]["doors"] if j % 10**6 == 788051]
    assert (k % 10**6, o % 10**6) == (788063, 788060)
    book = study["runs"][f"{variant}/22"]
    _, tickets, _ = CLOCK["OPTICS"]["books"](book["prior"], book["words"], chart)
    order, pages = CLOCK["history"](book, chart)

    def marks(h):
        return [(h, i) for i, word in enumerate(pages[h], 1) if word % 8 >= 3]

    k_marks, o_marks = marks(k), marks(o)
    low, high = CLOCK["project"](order, k_marks)
    offers = sorted((u, v) for u, v in tickets.items() if (u[0], v[0]) == (k, o))
    returns = sorted((u, v) for u, v in tickets.items() if (u[0], v[0]) == (o, k))
    assert len(offers) == 27
    first, last = offers[0][1], offers[-1][1]
    for request, sample in (offers[0], offers[-1]):
        reply, back = next((u, v) for u, v in returns if u > sample)
        # Direct K→O issue, O's sample, O→K issue and K return form a causal chain.
        assert request in order[sample] and sample < reply and reply in order[back]
        lower = sum(t < request for t in k_marks)
        upper = k_marks.index(back) + 1
        assert (lower, upper) == (low[sample], high[sample]) and upper == lower + 1
    CLOCK["replay_cuts"](order, k_marks, {first: low[first], last: low[last]})
    assert low[last] - low[first] == 23
    assert (low[last] - high[first], high[last] - low[first]) == (22, 24)
    dt = o_marks.index(last) - o_marks.index(first)
    arrivals = Counter(
        u[0] for u, v in tickets.items() if v[0] == o and first < v <= last
    )
    assert (
        arrivals[k] == 26 and set(arrivals) <= {y, k} and sum(arrivals.values()) == dt
    )
    extra = sorted(
        (u[1], v[1])
        for u, v in tickets.items()
        if (u[0], v[0]) == (y, o) and first < v <= last
    )
    known = {
        ("ring", "0"): ((23, 36), (57, 96)),
        ("ring", "1"): (None, (58, 103)),
        ("bypass", "0"): ((24, 37), (59, 100)),
        ("bypass", "1"): ((23, 39), (58, 102)),
    }
    science, pilot = known[guide, occupied]
    expected = [science] if science else []
    if variant == "echo":
        expected.append(pilot)
    assert extra == expected and dt == 26 + len(extra)
    return dt


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for width, panel in load(CLOCK["PILOT"] / "meter.json.gz").items():
        for guide in ("ring", "bypass"):
            for variant in ("echo", "withheld"):
                values = [measure(panel, guide, occ, variant) for occ in ("0", "1")]
                print(
                    width,
                    guide,
                    variant,
                    "vacant / occupied O credits",
                    *values,
                    "per 23 K-prefix ticks",
                )
