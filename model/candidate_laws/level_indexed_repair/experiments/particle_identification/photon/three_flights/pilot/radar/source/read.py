"""Read 160's return time and incoming door, then independently trace the question."""

from collections import Counter
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "read.py"))
load, lab = P["load"], P["LAB"]
BYPASS = (
    1950,
    1945,
    1932,
    1935,
    1930,
    2021,
    2044,
    2047,
    2042,
    2037,
    1994,
    2011,
    2014,
    2013,
    1988,
    1991,
    1984,
    1601,
    160,
)


def decode(row, key, bypass):
    sector, sense, vacant, stim, k, muted = map(int, key.split("/"))
    price = [
        next(n for n, w in enumerate(bids) if any(b % 8 < 3 for b in bytes.fromhex(w)))
        for bids in row["bids"]
    ]
    assert price == [1 + vacant, 1]
    pre, _ = P["signed"](row["stimulus"], False)
    if stim:
        assert pre[1940] == (
            [("in", 1947, 0)] if vacant else [("in", 1947, 0), ("out", 2035, 0)]
        )
    else:
        assert not pre
    after = {}
    for h, words in row["paid"].items():
        prefix = row["prefix"].get(h, "")
        assert words.startswith(prefix)
        if words != prefix:
            after[h] = words[len(prefix) :]
    log, parents = P["signed"](after, False)
    pc = log[160]
    queries = P["positions"](pc, "out", 167)
    arrivals = [
        (i, v) for i, (side, v, tag) in enumerate(pc) if side == "in" and v != 167
    ]
    assert len(queries) == len(arrivals) == 1 - muted
    assert len(P["positions"](pc, "in", 167)) == 64
    if muted:
        return None, bytes.fromhex(after["160"])
    issue = queries[0]
    start = sum(i < issue for i in P["positions"](pc, "in", 167))
    idx, bearing = arrivals[0]
    end = P["detector_date"](pc, idx)
    assert start == k and pc[idx][2] == 1
    duration = end - start
    if bypass:
        outgoing = lab["CLOSING"][::-1]
        route = outgoing[: outgoing.index(BYPASS[0])] + list(BYPASS)
        assert 1940 not in log
    else:
        outgoing = lab["CLOSING"][::-1]
        # Discover the returning branch from the tagged outgoing door at 1940;
        # compare with the frozen forecast only after reading the actual flight.
        reports = [v for side, v, tag in log[1940] if side == "out" and tag]
        assert len(reports) == 1 and reports[0] in (1943, 2035)
        returning = (
            lab["BASE"] if reports == [1943] else lab["targets"][f"s{sector}.{sense}"]
        )
        route = outgoing + returning[1:]
    assert route[0] == route[-1] == 160 and route[-2] == bearing
    for j, (u, v) in enumerate(pairwise(route)):
        receipt = P["first_marked"](log[v], "in", u)
        assert parents[v, receipt] == (u, issue)
        if j < len(route) - 2:
            issue = P["first_marked"](log[v], "out", route[j + 2])
            assert receipt < issue
        else:
            assert receipt == idx
    return (duration, bearing), bytes.fromhex(after["160"])


def main():
    seen = {}
    for bypass, name in ((False, "source"), (True, "bypass")):
        archive = load(HERE / f"{name}.json.gz")
        assert len(archive) == (12 if bypass else 48)
        counts = Counter()
        for key, row in archive.items():
            reading, journal = decode(row, key, bypass)
            sector, sense, vacant, stim, k, muted = map(int, key.split("/"))
            seen[bypass, sector, sense, vacant, stim, k, muted] = journal
            if reading is None:
                continue
            counts[reading] += 1
            if bypass:
                continue
            short = stim and not vacant
            delta = {(2, 1): 0, (2, -1): 1, (4, -1): 3, (4, 1): 4}[sector, sense]
            assert reading == (23 if short else 23 + delta, 1601 if short else 417)
        print(name, counts)
    for stim in (0, 1):
        for k, muted in ((2, 0), (5, 0), (2, 1)):
            assert (
                seen[True, 2, 1, 0, stim, k, muted]
                == seen[True, 2, 1, 1, stim, k, muted]
            )
    print(
        "60 priced source and guide comparisons; identical off-source terminal journals on the matched controls"
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
