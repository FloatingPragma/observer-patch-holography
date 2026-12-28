"""Read the compact observer records without running the meter or native service."""

from collections import Counter
from pathlib import Path
import gzip
import json
import math


HERE = Path(__file__).resolve().parent
record = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
rows = {(r["launch"], r["muted"], r["setting"]): r for r in record["trials"]}
assert len(rows) == 20
for r in rows.values():
    for phase in r["phases"].values():
        sent, arrived = Counter(), Counter()
        for key, book in phase.items():
            u = int(key)
            for letter in bytes.fromhex(book["words"]):
                side, payload = letter & 7, letter >> 3
                if side < 3:
                    sent[u, book["near"][side], payload] += 1
                else:
                    arrived[book["priority"][side - 3], u, payload] += 1
        assert sent == arrived


def room(r):
    return [
        {
            u: book
            for u, book in phase.items()
            if int(u) in (2937, 2766, 2603, 2442, 2446)
        }
        for phase in r["phases"].values()
    ]


for setting in ("locked4", "local5", "tagDelay"):
    assert room(rows["short", True, setting]) == room(rows["detour", True, setting])
    assert rows["detour", True, setting]["flightClockX"] == [1, 2]
    assert rows["short", True, setting]["flightClockX"] == [1]

for path in ("short", "detour"):
    assert rows[path, False, "locked4"]["remote"] == "above"
    assert rows[path, False, "local5"]["remote"] == "below"
    assert rows[path, False, "forward"]["remote"] == "below"
    assert rows[path, False, "reverse"]["remote"] == "above"
assert rows["short", False, "tagDelay"]["remote"] == "above"
assert rows["detour", False, "tagDelay"]["remote"] == "below"
assert rows["detour", True, "tagDelay"]["remote"] == "above"
assert (
    rows["local", False, "locked4"]["meterInput"]
    == rows["short", True, "locked4"]["meterInput"]
)
assert rows["sham", False, "locked4"]["remote"] == "blank"

interval = json.loads((HERE.parent / "dwell/branches.json").read_bytes())[
    "groundReferenceRange"
]
for t in (4, 5):
    lo, hi = [math.sin(t * E) for E in interval]
    assert hi < -0.52 if t == 5 else lo > -0.52
    print(f"Dwell {t} forecast [{lo:.8f}, {hi:.8f}]")
print(
    "All twenty acquisitions conserve matched paid payloads; the muted room books are identical."
)
