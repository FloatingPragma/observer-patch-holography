"""One delayed agreement on each admitted date. Complement means reversing the retained sign."""

from collections import Counter
from pathlib import Path
from runpy import run_path

L = run_path(str(Path(__file__).with_name("read.py")))
sign = L["R"]["sign"]


def compare(pairs):
    codes = {j: v for _, j, v, _ in L["dates"](pairs)}
    positive = Counter()
    missing = Counter()
    paths = Counter()
    for i in (0, 1, 2):
        dates = list(L["keep"](L["dates"](pairs), i))
        assert len(dates) == 8
        for t, j, v in dates:
            first = sign(i & v)
            path = tuple(codes[j + k] for k in range(5))
            paths[path] += first
            # One query, no time stamp, sign or raw payment released separately.
            assert t < j + 4 <= 104
            paid = pairs[j + 3][0]
            positive[i] += int((first == 1) == paid)
            if not paid:
                missing[v] += first
    # Any sign function of the full five-code path still cancels exactly.
    assert all(mass == 0 for mass in paths.values())
    assert +missing == {7: 1} and not -missing
    return tuple(positive[i] for i in (0, 1, 2))


def check():
    counts = Counter()
    for f, _, pairs, pulse in L["source_words"]():
        if pulse is not None:
            row = compare(pairs)
            assert row == (6, 1, 4)
            counts[f, row] += 1
    assert counts.total() == 256
    print("Agreement counts by F and Z,L,R", dict(counts))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
