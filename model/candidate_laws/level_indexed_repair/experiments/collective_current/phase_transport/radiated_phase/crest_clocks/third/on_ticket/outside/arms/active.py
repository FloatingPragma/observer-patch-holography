"""Reconstruct every ordinary entry and place each active reply without refitting."""

from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
CLOCK = run_path(str(HERE / "count_clock.py"))
READER = CLOCK["READER"]
LOG = CLOCK["LOG"]
MIXED = (402, 403, 411, 430, 432, 519, 520, 521, 643, 696)
DENSE = tuple(range(400, 698))


def predict(dates, marks):
    """Expand ordinary times, add each response, and sort to predict the books."""
    rows = {u: [(48*k+t, side, v) for k in range(150)
                for t, (side, v, _) in zip(dates[u], word, strict=True)] for u, word in LOG.items()}
    for m in marks:
        pilot = 24*(m-400)
        for wait, v in enumerate((1949, 1945, 1947), 1):
            rows[1950].append((pilot+wait, "out", v))
            rows.setdefault(v, []).append((pilot+wait+1, "in", 1950))
    for u in (1945, 1950, 1947, 1949):
        if u in rows:
            rows[u].sort()
    return rows


def verify(delivered, marks, dates):
    actual, pairs = READER["signed"](delivered, False)
    predicted = predict(dates, marks)
    assert predicted.keys() == actual.keys()
    for u, row in predicted.items():
        assert len(row) == len(actual[u])
        last = None
        for (t, side, v), entry in zip(row, actual[u]):
            assert (side, v, 0) == entry
            assert last is None or t > last
            last = t
    assert len(pairs) == 150*1140+3*len(marks)
    for (v, j), (u, i) in pairs.items():
        assert predicted[v][j][0]-predicted[u][i][0] == 1
    slots = [j for j, entry in enumerate(actual[1945]) if entry[:2] == ("in", 1950)]
    assert [j-i for i, j in enumerate(slots)] == [
        7*((m-400)//2)+(8 if m % 2 else 4) for m in marks
    ]
    return len(pairs)


def calibration():
    for y in (32, 33):
        dates = CLOCK["witness"](24, 1, 34, 43, 3, y, 1, replies=True)
        assert all(t == int(t) for row in dates.values() for t in row)
        assert list(dates[1950]) == [0, 24]
        yield dates
    yield from CLOCK["extremes"]()


def check_load():
    # Earlier exposures only archived the four changing books. Explicitly
    # supply the 150 ordinary copies for the untouched homes.
    root = CLOCK["RULER"]
    ordinary = READER["load"](root / "feedback/period.json.gz")
    base = {u: w*150 for u, w in ordinary.items()}
    changes = READER["load"](root / "work_clock/load_test/marks.json.gz")
    for n in (1, 2, 3, 10):
        row = changes[str(n)]
        assert set(row) == {"1945", "1947", "1949", "1950"}
        for dates in calibration():
            verify(base | row, tuple(437+20*k for k in range(n)), dates)
    print("All four clocks cover all four previous load controls.")


def main():
    data = READER["load"](HERE / "active.json.gz")
    assert set(data) == {"mixed", "dense"}
    for dates in calibration():
        for label, marks in (("mixed", MIXED), ("dense", DENSE)):
            n = verify(data[label], marks, dates)
            print(label, len(marks), "responses and", n, "matched payments")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions and run without arguments.")
    main()
    check_load()
