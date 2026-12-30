"""Compare three local credit clocks at paid, matched event pairs."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READER = run_path(str(HERE / "clock_read.py"))["G"]


def indices(book, side, peer):
    return [
        i for i, (direction, u, _) in enumerate(book) if (direction, u) == (side, peer)
    ]


def span(book, left, right):
    assert 0 <= left < right < len(book)
    return sum(side == "in" for side, _, _ in book[left + 1 : right + 1])


def read(raw, n, dense, paired):
    logs, parents = READER["signed"](raw, False)
    f, pilot, guide = (logs[u] for u in (62737, 1945, 1950))
    fissues = indices(f, "out", 62742)
    seen = indices(pilot, "in", 1932)
    start = int(dense or paired)
    first, last = seen[start], seen[-1]
    anchors = indices(pilot, "out", 1950)
    deliveries = indices(guide, "in", 1945)
    # First issue following each report, matched to its signed receipt.
    ticks = [next(k for k, i in enumerate(anchors) if i > cut) for cut in (first, last)]
    begin, end = (deliveries[i] for i in ticks)
    for k in ticks:
        assert parents[1950, deliveries[k]] == (1945, anchors[k])
    assert all(e[:2] == ("in", 1945) for e in guide[begin + 1 : end + 1])
    return (
        span(f, fissues[start], fissues[start + n]),
        span(pilot, first, last),
        span(guide, begin, end),
    )


def main():
    records = READER["load"](HERE / "reports.json.gz")
    controls = READER["load"](HERE / "long.json.gz")
    anchor = read(records["128/0/0/4/1603"], 128, False, False)
    conversion = Fraction(anchor[2], anchor[0])
    assert conversion == Fraction(2, 3)
    for key, row in records.items():
        n, dense, late, _, _ = map(int, key.split("/"))
        src, issuer, dest = read(row, n, dense, False)
        assert (
            src == 3 * n
            and issuer == (n if dense else 1)
            and dest == conversion * src + late
        )
    for key, row in controls.items():
        src, issuer, dest = read(row, 2048, False, True)
        assert (src, issuer, dest) == (6144, 2, 4096 + int(key))
        print("Source, reporting station and guide receipt spans", src, issuer, dest)
    print("Prompt ratio on matched marks", conversion)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
