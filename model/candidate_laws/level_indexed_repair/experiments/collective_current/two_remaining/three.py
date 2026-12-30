"""An independent check using only the tickets of 0, 3 and one relay."""

from collections import defaultdict
from itertools import groupby
from pathlib import Path
from runpy import run_path


def three(sites, relay=8):
    stamps = {}
    sent, received = defaultdict(list), defaultdict(list)
    for h in (0, 3, relay):
        near, priority, raw = sites[h]
        n = 0
        for issue, part in groupby(bytes.fromhex(raw), key=lambda x: (x & 7) < 3):
            block = bytes(part)
            if issue:
                for i, x in enumerate(block):
                    sent[h, near[x & 7]].append((n if i < 3 else None, x >> 3))
            else:
                n += 1
                stamps[h, n] = block
                for x in block:
                    received[priority[(x & 7) - 3], h].append((n, x >> 3))

    def matches(sender, receiver, offset, first, last):
        wire = sender, receiver
        links = {}
        for (i, label), (j, other) in zip(sent[wire], received[wire], strict=True):
            assert label == other
            if i is not None:
                assert i not in links
                links[i] = j
        assert all(links[i] == i + offset for i in range(first, last + 1))

    k = next(i for h, i in stamps if h == 0 and len(stamps[h, i]) < 3)
    assert len(stamps[0, k]) == 2
    assert all(len(stamps[0, i]) == 3 for i in range(1, k))
    assert len(stamps[0, k + 1]) == 3
    # Compare only identical full intake bytes, including every payload.
    full = bytes.fromhex("fbfcfd")
    assert stamps[0, k + 1] == full
    first = k
    while first > 1 and all(stamps[h, first - 1] == full for h in (0, 3, relay)):
        first -= 1
    assert first < k and stamps[3, k] == stamps[3, k + 1] == stamps[relay, k] == full
    matches(3, relay, 0, first, k)
    matches(relay, 3, 1, first, k)
    matches(3, 0, 0, first, k + 1)
    # Before k the completed credit is 3i. At k+1 it is 3k+2.
    return k, first, (2, k + 1 - first), k - first + 1


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for case, sites in run_path(str(Path(__file__).with_name("dial.py")))["samples"]():
        if case[0] == 202 and case[1] > 7481:
            for relay in (8, 10):
                print(case, relay, three(sites, relay))
