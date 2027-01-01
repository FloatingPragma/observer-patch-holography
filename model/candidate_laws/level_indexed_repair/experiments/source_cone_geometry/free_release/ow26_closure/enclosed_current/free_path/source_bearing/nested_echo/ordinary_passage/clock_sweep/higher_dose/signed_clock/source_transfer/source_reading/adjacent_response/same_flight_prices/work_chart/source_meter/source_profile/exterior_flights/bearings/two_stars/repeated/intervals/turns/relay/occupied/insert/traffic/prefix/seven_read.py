"""What 7 can learn at the receipt, and a local timing comparison for three pairs."""
from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "third.py"))
R = T["R"]
DIGEST = "f510b79f72c5c730248b05c6c93caf4da0ad7a2866ff4a76324d852bd56ace5b"


def check(solve=True):
    old = R["load"](HERE.parent / "books.json.gz", R["T"]["DIGEST"])
    original = R["load"](HERE / "replies.json.gz", R["DIGEST"])
    received = R["load"](HERE / "seven.json.gz", DIGEST)
    assert set(old) == set(original) == set(received) and len(old) == 2
    a, b = received.values()
    assert a == b
    assert len(a) == 12
    assert len(original) == 2 and list(original.values())[0] == list(original.values())[1]
    origin = next(iter(old.values()))
    rows = next(iter(original.values()))["arms"]
    counts = Counter()
    for e, j in product((0, 1), (8, 14, 60)):
        dates = []
        for x in (0, 1):
            key = f"{e}/{j}/{x}/{0 if x else 1+int(j == 60)}"
            row, receipt = rows[key], a[key]
            entry = dict(receipt["event"])
            reported = entry.pop("latestForeignCredit")
            current = (receipt["prior"], entry)
            if x:
                assert current == previous
            previous = current
            assert entry["clock"]["credit"] == 103+3*j
            assert entry["contact"][1:] == [2, 30+j]
            baseline = {8: 57, 14: 72, 60: 192}[j]
            assert reported == baseline+2*x
            u, v, w = (bytes.fromhex(row["words"][s]) for s in ("16", "33", "7"))
            end = row["after"]["16"]
            assert u[end:end+2] == bytes((1, 2))
            # Match the two next issues of 16 by the two directed ordinals.
            n = u[:end+1].count(1)
            i = [k for k, op in enumerate(v) if op == 3][n-1]
            k = entry["version"]-receipt["start"]-1
            assert k == 6*j+17 and w[k] == 4
            assert u[:end+2].count(2) == w[:k+1].count(4)
            # Units of 1/1536. Shift only this receipt at 7 by zero or epsilon.
            change = 3*((reported-baseline)//2)
            fixed = T["compare"](row, origin["roster"], e, counts,
                                 solve=solve, shift7=(k, change))
            # The close at 16 stays fixed. Both next receipts move.
            dates.append((fixed[16, end-1], fixed[33, i], fixed[7, k]))
        assert [v-u for u, v in zip(*dates, strict=True)] == [0, 3, 3]
    if solve:
        assert counts["deliveries"] == 452716
    return 2*len(received)*3, counts["deliveries"]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
