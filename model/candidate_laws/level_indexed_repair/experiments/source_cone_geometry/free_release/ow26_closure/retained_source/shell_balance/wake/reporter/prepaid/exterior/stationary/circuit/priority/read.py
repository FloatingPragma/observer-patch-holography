"""Read the order and contents of reciprocal paid tickets without a common clock."""

import gzip
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
EXTERIOR = HERE.parents[2]
ORIGINAL = run_path(str(EXTERIOR / "read.py"))
TARGET = (23, 16, 1)
REPORT = (113, 16, 1)
BIT = 16


def strict_past(prior, event):
    result = set()
    pending = [event]
    while pending:
        for previous in prior[pending.pop()]:
            if previous not in result:
                result.add(previous)
                pending.append(previous)
    return result


def check():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    previous = json.loads(gzip.decompress((EXTERIOR / "books.json.gz").read_bytes()))
    roster = data["roster"]
    b, c = data["sourceHomes"]
    for name, donor in zip(("B3", "C3"), previous["donors"], strict=True):
        row = data["rows"][name]
        old = previous["rows"][str(donor)]["trials"]["3"]
        assert row["arms"]["ordinary"]["plain"]["words"] == old["plain"]["words"]
        assert row["before"] == old["before"]
        prices = tuple(ORIGINAL["quote"](row["before"], h, roster) for h in (b, c))
        assert prices == ((1, 2) if name == "B3" else (2, 1))
        for arm, panel in row["arms"].items():
            cut = "2" if arm == "later113" else "1"
            for kind in ("plain", "marked"):
                assert panel[kind]["cuts"][cut] == row["arms"]["ordinary"][kind]["cuts"][cut]
                assert panel[kind]["cuts"]["1"]["113"] == "03"
            local, prior, marks = ORIGINAL["ordered_tickets"](panel["marked"]["words"], roster)
            baseline, _, clear = ORIGINAL["ordered_tickets"](panel["plain"]["words"], roster)
            assert baseline == local and not any(clear.values())
            assert all(v in (0, BIT) for v in marks.values())
            assert local[113][0] == (16, 113, 1) and marks[local[113][0]] == 0
            assert next(e for e in local[113] if e[0] == 113) == REPORT
            at = local[16].index(TARGET) + 1
            first = next(i for i, e in enumerate(local[16], 1) if e[1] == 16 and marks[e])
            if arm == "at113":
                assert (at, first) == (8, 4)
                assert local[113][1] == REPORT and local[16][first - 1] == REPORT
                assert local[113][2:] == [(16, 113, 2), (113, 118, 1)]
                relay = (16, 23, 2)
                assert REPORT in strict_past(prior, relay) and relay in strict_past(prior, TARGET)
                assert marks[REPORT] == marks[relay] == marks[TARGET] == BIT
            else:
                assert first == 8 and marks[TARGET] == 0
                assert at == (4 if name == "B3" and arm == "at23" else 6)
                assert TARGET in strict_past(prior, REPORT)
            after = tuple(ORIGINAL["quote"](panel["after"], h, roster) for h in (b, c))
            if name == "B3":
                assert after == (1, 1) and local[b] and local[c]
                assert all(TARGET in strict_past(prior, event) for h in (b, c) for event in local[h])
            else:
                assert after == prices and not local.get(b) and not local.get(c)
            print(f"{name} {arm}: first tagged 16 receipt at entry {first},"
                  f" matched 23→16 payment at entry {at}, payload {marks[TARGET]}.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
