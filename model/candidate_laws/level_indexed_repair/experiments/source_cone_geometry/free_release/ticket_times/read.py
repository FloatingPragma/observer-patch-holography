"""Construct a ticket ordering from the individual signed books alone."""

from bisect import bisect_right
from collections import deque
from fractions import Fraction
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent


def replay(row, anchor=0):
    """Pair consecutive available issue/receipt heads. A drain issue stands alone."""
    sink = row["sink"]
    words = [b""] * sink
    doors = [()] * sink
    hear = [()] * sink
    for key, encoded in row["books"].items():
        h = int(key)
        words[h] = bytes.fromhex(encoded)
        doors[h], hear[h] = row["doors"][key], row["listen"][key]
    cursor = [0] * sink
    ready = deque()
    queued = bytearray(sink)

    def offer(h):
        if not queued[h]:
            ready.append(h)
            queued[h] = True

    for h in range(sink):
        if words[h]:
            offer(h)
    ended, matched, anchor_blocks = 0, 0, []
    samples = {}
    while ready:
        h = ready.popleft()
        queued[h] = False
        i = cursor[h]
        if i == len(words[h]):
            continue
        code = words[h][i]
        side = code % 8
        if side >= 3:
            continue
        v = doors[h][side]
        if v != sink:
            j = cursor[v]
            if j == len(words[v]):
                continue
            recv = words[v][j]
            if recv % 8 < 3 or hear[v][(recv % 8) - 3] != h:
                continue
            assert code // 8 == recv // 8
            cursor[v] += 1
            matched += 1
            category = (h == anchor, v == anchor)
            if category not in samples:
                samples[category] = ended, h, v
            if v == anchor:
                anchor_blocks.append(ended)
        cursor[h] += 1
        ended += 1
        for station in (h,) if v == sink else (h, v):
            idx = cursor[station]
            if idx < len(words[station]):
                port = words[station][idx] % 8
                assert port < 6
                offer(station if port < 3 else hear[station][port - 3])
    unresolved = sum(len(t) - c for t, c in zip(words, cursor, strict=True))
    assert ended + matched + unresolved == sum(map(len, words))
    return ended, matched, unresolved, anchor_blocks, samples


def control(row, ring):
    """The first two circuit contacts at each sender and receiver force the inequality."""
    k = len(ring) // 2
    recv_gaps = []
    for j in range(k):
        h, v = ring[2 * j : 2 * j + 2]
        prev = ring[2 * j - 1]
        nxt = ring[(2 * j + 2) % len(ring)]
        sender = bytes.fromhex(row["books"][str(h)])
        outgoing = [row["doors"][str(h)][b % 8] for b in sender[:3]]
        assert all(b % 8 < 3 for b in sender[:3]) and outgoing.index(
            prev
        ) < outgoing.index(v)
        receiver = bytes.fromhex(row["books"][str(v)])
        wave = []
        for b in receiver:
            if b % 8 < 3:
                break
            wave.append(row["listen"][str(v)][b % 8 - 3])
        assert wave.index(h) < wave.index(nxt)
        recv_gaps.append(wave.index(nxt) - wave.index(h))
    print("Changed priority. Ordered receiver gaps on the funded circuit:", recv_gaps)
    assert ring == [0, 9, 14, 13, 2, 7] and recv_gaps == [1, 1, 1]
    return recv_gaps


def test_datings(dates, samples, anchor=0):
    # Assign the first receipt date 1. Every subsequent receipt has its ledger date.
    largest = max(b - a for a, b in zip(dates, dates[1:]))
    scale = Fraction(1, 4 * largest)

    def block_end(rank):
        j = bisect_right(dates, rank)
        if j == 0:
            return Fraction(1 + rank - dates[0])
        if j == len(dates):
            return Fraction(j + rank - dates[-1])
        return j + Fraction(rank - dates[j - 1], dates[j] - dates[j - 1])

    assert all(block_end(rank) == j for j, rank in enumerate(dates, 1))
    widths = [
        lambda h, v: 1,
        lambda h, v: 3 if anchor in (h, v) else 1,
        lambda h, v: 1 if anchor in (h, v) else 3,
    ]
    # A single scale works for all three competing profiles, everywhere in this run.
    # The minimum gap proves separation even for the tickets not printed individually.
    assert 3 * scale < Fraction(1, largest)
    for width in widths:
        for rank, h, v in samples.values():
            end = block_end(rank)
            start = end - width(h, v) * scale
            assert block_end(rank - 1) < start < end
            if v == anchor:
                assert end.denominator == 1
    return largest


def main():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    for name, row in data["runs"].items():
        count, paired, unresolved, dates, samples = replay(row)
        if name == "cyclic":
            assert unresolved > 0
            control(row, data["ring"])
            continue
        assert unresolved == 0 and len(dates) > 1
        # Choose block-end spacings so all consecutive receipts at 0 are one apart.
        # Prefix and suffix may use unit spacings. All assigned widths fit with room.
        largest = test_datings(dates, samples)
        print(
            name,
            paired,
            "bilateral tickets;",
            count - paired,
            "drain issues;",
            len(dates),
            "receipts at 0; max blocks per interreceipt interval",
            largest,
        )
    assert data["runs"]["cyclic"]["doors"] == data["runs"]["ordinary"]["doors"]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions and use no arguments.")
    main()
