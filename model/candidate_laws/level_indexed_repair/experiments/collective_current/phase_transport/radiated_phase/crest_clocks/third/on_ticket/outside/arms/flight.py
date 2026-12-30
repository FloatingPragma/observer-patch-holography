"""Bind two independently measured return ratios to the five priced deliveries."""

import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
AUDIT = run_path(str(HERE / "read.py"))
LAB = AUDIT["LAB"]
F, P, R, B = (LAB[k] for k in ("F", "P", "R", "B"))
FIRST = (HERE.parents[7] / "particle_identification/photon/three_flights/pilot"
         / "radar/source/retained/common_clock/witness/leg_time/first_receipt")


def check():
    old = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    flights = json.loads(gzip.decompress((HERE / "flights.json.gz").read_bytes()))
    assert set(flights) == {f"{r}/{v}" for r in (48, 52, 56, 60) for v in (0, 1)}
    for key, row in flights.items():
        AUDIT["audit"](row)
        other = old[key + "/2/three"]["books"]
        common = set(row["books"]) & set(other)
        assert {str(u) for u in (F, P, R, 62739, 62748)} <= common
        assert all(other[u] == row["books"][u] for u in common)
        near, order, w = LAB["decode"](row, F)
        assert near == [P, R, B] and order == [R, B, P]
        assert w[39:60] == bytes(map(int, "132345012405132345012"))
        for t, numbers in ((0, (46, 50, 58)), (1, (47, 52, 59))):
            assert [i+1 for i, x in enumerate(w[:60]) if x == t][7:] == list(numbers)
        # 8 and 10 come in joint batches. The two ninth payments are
        # separated by a receipt. They cannot date a shared midpoint.
        marks = [(i, i) for i in (1, 2, 8, 9, 10)]
        for side, split in enumerate(((2, 6), (4, 4))):
            readings = LAB["reader"](row, side, marks)
            assert readings[0, 1] == (4, True) and readings[2, 4] == (8, True)
            assert readings[2, 3] == (split[0], False)
            assert readings[3, 4] == (split[1], False)

    # Recheck original 17-book label erasure and continuity to the 19 books,
    # including B outside both arms. No extrapolation of work to fresh radii.
    survey = json.loads(gzip.decompress((HERE.parents[1] / "survey.json.gz").read_bytes()))
    for v in (0, 1):
        books = old[f"52/{v}/2/three"]["books"]
        prefix = survey[f"{v}/2/three/plain"]["cuts"]["zero"]
        assert {str(u) for u in (F, R, P, B, 62739, 62748)} <= set(prefix)
        assert all(books[u][2] == word for u, word in prefix.items())
    run_path(str(FIRST / "read.py"))["train"]()
    print("Both groups fix the full flight bracket in eight runs. Neither fixes the split.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
