"""Reconstruct two orders from matched versions and test independent volume sampling."""

from collections import defaultdict
from graphlib import TopologicalSorter
from hashlib import sha256
import json
from math import comb, factorial, perm
from pathlib import Path

import numpy as np

FIXTURES = Path(__file__).resolve().parents[2] / "fixtures"


def tickets(z):
    """Index original entries, retaining the issue and receipt of each working ticket."""
    tape = z["tape"].tolist()
    near, priority = z["near"].tolist(), z["priority"].tolist()
    start = z["start"].tolist()
    sent, heard = defaultdict(list), defaultdict(list)
    homes = []
    order = TopologicalSorter()
    for h, (lo, hi) in enumerate(zip(start, start[1:])):
        for i in range(lo, hi):
            homes.append(h)
            if i > lo:
                order.add(i, i - 1)
            else:
                order.add(i)
            op = tape[i] & 7
            if op < 3:
                dest = near[h][op]
                if dest != len(near) - 1:  # the collector has no book
                    sent[h, dest].append(i)
            else:
                heard[priority[h][op - 3], h].append(i)
    assert len(homes) == len(tape) and sent.keys() == heard.keys()
    peer = {}
    for link, issues in sent.items():
        for a, b in zip(issues, heard[link], strict=True):
            assert tape[a] >> 3 == tape[b] >> 3
            order.add(b, a)
            peer[a], peer[b] = b, a
    credits = [int((op & 7) >= 3) for op in tape]
    assert 2 * sum(credits) == len(peer)
    return homes, tuple(order.static_order()), peer, credits


def sweep(order, homes, peer, keep):
    """Count selected ancestors by home, including paths through omitted versions."""
    # The past on any one book is a prefix. In reverse it is a suffix.
    size = max(homes) + 1
    books = np.zeros((size, size), dtype=np.int32)
    heights = [0] * size
    flight = {}
    counts = [0] * len(homes)
    longest = (0, 0)
    for i in order:
        h = homes[i]
        row = books[h]
        arriving = i in flight
        if arriving:
            other, height = flight.pop(i)
            np.maximum(row, other, out=row)
            heights[h] = max(heights[h], height)
        if keep[i]:
            counts[i] = int(row.sum())
            row[h] += 1
            heights[h] += 1
            longest = max(longest, (heights[h], -i))
        if i in peer and not arriving:
            flight[peer[i]] = (row.copy(), heights[h])
    assert not flight
    return counts, longest[0], -longest[1]


def measure(z, graph, receipts_only):
    homes, order, peer, credits = graph
    keep = credits if receipts_only else [1] * len(homes)
    past, k, end = sweep(order, homes, peer, keep)
    future, reverse_k, _ = sweep(reversed(order), homes, peer, keep)
    assert k == reverse_k and sum(past) == sum(future)
    n = sum(keep)
    d, neg_witness = max((n - 1 - past[i] - future[i], -i) for i in order if keep[i])
    start = z["start"].tolist()

    def name(i):
        h = homes[i]
        return h, i - start[h] + 1, sum(credits[start[h] : i + 1])

    return (n, k, d), name(end), name(-neg_witness), sum(past)


def certified(n, k, d, split, digits):
    """Check both union bounds against 10**(-digits) using integers and pi < 22/7."""
    chain = perm(n, k) * (176 * split**3) ** (k - 1)
    window = n * comb(n - 1, d) * 5**d
    return (
        chain * 10**digits < factorial(4 * k - 3) * 7 ** (k - 1)
        and window * 10**digits < (2 * split) ** d
    )


# (size, longest chain, most incomparables), split in T/L, decimal exponent.
CASES = (
    (((6254, 473, 948), 77, 250), ((3070, 242, 433), 54, 33)),
    (((154510, 3315, 8074), 279, 2755), ((77018, 1748, 4053), 199, 805)),
)


def check():
    manifest = json.loads((FIXTURES / "release.json").read_text())
    for level, cases in enumerate(CASES):
        (run,) = (r for r in manifest["runs"] if r["run"] == f"LIR-01-WHOLE-L{level}")
        path = FIXTURES / run["file"]
        assert sha256(path.read_bytes()).hexdigest() == run["fileSHA256"]
        with np.load(path, allow_pickle=False) as z:
            graph = tickets(z)
            for only_receipts, (expected, split, digits) in zip(
                (False, True), cases, strict=True
            ):
                observed, end, witness, pairs = measure(z, graph, only_receipts)
                assert observed == expected
                assert certified(*observed, split, digits)
                # Replace either observed threshold by its trivial minimum.
                n, k, d = observed
                assert not certified(n, 1, d, split, 6)
                assert not certified(n, k, 0, split, 6)
                print(
                    level,
                    "credits" if only_receipts else "entries",
                    observed,
                    "end",
                    end,
                    "witness",
                    witness,
                    "comparable pairs",
                    pairs,
                )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
