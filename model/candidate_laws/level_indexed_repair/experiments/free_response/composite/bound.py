"""Test necessary conditions for co-location, independent of the guide design."""

from collections import Counter
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
reader = runpy.run_path(str(HERE / "verify.py"))
Q = reader["Q"]
solver = runpy.run_path(str(reader["CHARGE"] / "transfer/second/extension/reunion.py"))
Counts = solver["Counts"]


def check():
    limits = Counter()
    for w in sorted(Q):
        test = Counts(w, Q, Q[w], units=2)
        assert len(test.targets) == 85 and len(test.sites) == 148
        test.check()
        limits[test.cap] += 1
    print(sorted(limits.items()), flush=True)


def controls():
    tested = 0
    for w, x, y, tickets in reader["verify"]():
        test = Counts(w, Q, Q[w], ready={}, units=2)
        assert all(i in test.sites and j in test.sites for i, j in tickets)
        assert test.accepts(x, tickets, {x, y})
        assert not test.accepts(x, tickets, {x})
        missing = tickets.copy()
        missing[y, x] -= 1
        assert not test.accepts(x, missing, {x, y})
        tested += 1
    print(tested, "two-register controls")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
    controls()
