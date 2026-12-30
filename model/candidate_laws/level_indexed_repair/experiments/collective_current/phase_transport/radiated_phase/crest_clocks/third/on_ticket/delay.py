"""Sharp tagged-flight bounds on two fixed receipt clocks. No dates from service."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "common.py"))
F, R, P = LAB["F"], LAB["R"], LAB["P"]


def brackets(row, books):
    ev = LAB["decode"](row, books)
    words = LAB["directions"](ev)
    # One strict assignment in eighths of a tick. The proof moves only
    # the three interior dates in each period, preserving their order.
    pins = LAB["anchors"](ev, 2)
    assert LAB["C"]["precedences"](words, {F: P, R: F}, pins)[1] > 0
    assert len(set(pins.values())) == len(pins)
    phases = Counter()
    for (u, i), date in pins.items():
        w = words[u]
        n, phase = divmod(date, 8)
        tick = -P if u == F else -F
        assert w[:i+1].count(tick) == n
        assert n > 0 and tick in w[i+1:]
        assert (u, w[i]) == {2: (F, R), 4: (R, -F), 5: (R, F), 7: (F, -R)}[phase]
        phases[phase] += 1
    count = phases[2]
    assert count in (1, 2) and phases == {p: count for p in (2, 4, 5, 7)}
    return count


def check():
    for name, expected in (("survey", (16, 24)), ("transfer", (144, 208))):
        records = LAB["load"](HERE / (name + ".json.gz"))
        counts = []
        for key, row in records.items():
            if key.endswith("/plain") or "/blank/" in key:
                continue
            books = row["cuts"]["zero"] if name == "survey" else row["books"]
            counts.append(brackets(row, books))
        assert (len(counts), sum(counts)) == expected
        print(name, len(counts), "histories,", sum(counts), "returns bracketed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
