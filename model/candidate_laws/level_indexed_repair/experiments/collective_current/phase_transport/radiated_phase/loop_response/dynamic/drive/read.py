"""A record-only midpoint test at two payees on three independent material clocks."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
RING, OUT, PILOTS = BASE["RING"], BASE["OUT"], BASE["PILOTS"]
CLOCK, FEED = 63112, 62737
MOTORS = (*BASE["MOTORS"], CLOCK)
PATTERNS = {
    "A": (2, 1, 0, 1),
    "B": (0, 1, 2, 1),
    "C": (1, 1, 1, 1),
    "off": (0, 0, 0, 0),
}
TICKS = 80


def inspect(chart, trial, shape, shutter):
    books = trial["words"]
    pairs = BASE["receipts"](chart, books)
    for m in MOTORS:
        assert all(pairs[m, v] == TICKS for v in chart[str(m)][0])
    expected = [shape[t % 4] if t < 40 else 0 for t in range(TICKS)]
    enrolled = Counter()
    tick = 0
    for w in bytes.fromhex(books[str(FEED)]):
        port = w % 8
        if port < 3:
            if chart[str(FEED)][0][port] == RING[0]:
                assert tick > 0
                enrolled[tick] += 1
        elif chart[str(FEED)][1][port - 3] == CLOCK:
            tick += 1
    actual = [enrolled[t] for t in range(1, TICKS + 1)]
    assert (
        tick == TICKS
        and [a - b for a, b in zip(actual, trial["held"], strict=True)] == expected
    )
    if shutter:
        assert actual == [2] * 40 + [0] * 40
    else:
        assert actual == expected and sum(trial["held"]) == 0
    assert all(pairs[FEED, v] == sum(actual) for v in chart[str(FEED)][0])
    assert trial["cost"] == sum(actual) * 3
    assert trial["collector"] == TICKS * 3 * 3 + sum(actual) * 2 + sum(trial["held"])
    assert trial["ring"] == [1] * 6
    data = {}
    for site, m, sender in zip(OUT, MOTORS, PILOTS):
        tick = 0
        h = Counter()
        for w in bytes.fromhex(books[str(site)]):
            assert 3 <= w % 8 < 6
            source = chart[str(site)][1][w % 8 - 3]
            if source == m:
                tick += 1
            else:
                assert source == sender and tick > 0
                h[tick] += 1
        assert tick == TICKS
        data[site] = h
    return data, BASE["outgoing"](chart, pairs)


def main():
    data = BASE["load"](HERE / "books.json.gz")
    clocks = BASE["load"](HERE.parent / "books.json.gz")
    for k, arms in data.items():
        for arm, r in arms.items():
            assert r["arrival"] == clocks[k][arm]["arrival"]
            assert all(
                r["start"][u] == row for u, row in clocks[k][arm]["start"].items()
            )
            for p in (0, 1):
                rows = {}
                for label, shape in PATTERNS.items():
                    open_, shutter = [r["trials"][f"{p}/{label}/{q}"] for q in (0, 1)]
                    rows[label] = inspect(r["chart"], open_, shape, False)
                    assert rows[label] == inspect(r["chart"], shutter, shape, True)
                    for u in OUT:
                        assert open_["words"][str(u)] == shutter["words"][str(u)]
                for a in ("A", "B", "C"):
                    assert [
                        x - y for x, y in zip(rows[a][1], rows["off"][1], strict=True)
                    ] == [18, 7, 3, 2, 3, 7]
                defects = []
                for u in OUT:
                    a, b, c = [rows[label][0][u] for label in ("A", "B", "C")]
                    d = {t: a[t] + b[t] - 2 * c[t] for t in range(1, TICKS + 1)}
                    first = next(t for t, n in d.items() if n)
                    assert sum(d.values()) == 0
                    phase = BASE["quarter"](d)
                    defects.append(phase)
                    if k.endswith("0/0") and arm == "both":
                        print(
                            "even first" if p == 0 else "odd first",
                            u,
                            "first defect",
                            first,
                            [h[first] for h in [a, b, c]],
                            "A+B-2C at quarter cycle",
                            phase,
                        )
                expected = {
                    "both": [[(0, 0), (4, 0)], [(0, -4), (0, 0)]],
                    "blank": [[(2, 0), (-4, 0)], [(0, 0), (0, 4)]],
                }
                assert defects == expected[arm][p]
    print(
        "Verified all 64 exposures including zero-drive controls; forty-grant inputs give the same integrated work, and both cashiers pass the shutter check."
    )


if __name__ == "__main__":
    assert __debug__
    main()
