"""Exact horizons for consecutive product and sign records on a supplied reader."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "check.py"))
SOURCE, READER, N = C["SOURCE"], C["READER"], C["N"]
WIDTH = 19


def windows():
    # Prefer an unused suffix followed by one. Check the whole cycle independently.
    cycle = bytearray(WIDTH)
    seen = bytearray(N)
    suffix = 0
    for _ in range(N):
        assert not seen[suffix]
        seen[suffix] = 1
        suffix = (suffix << 1) % N
        bit = 1 - seen[suffix + 1]
        cycle.append(bit)
        suffix |= bit
    assert suffix == 0 and all(seen) and N == 2**WIDTH
    # From position i, the low 19 bits are in forward order (bit 0 first).
    blocks = [0] * N
    word = 0
    for i in reversed(range(N + WIDTH - 1)):
        word = ((word << 1) | cycle[i]) % N
        if i < N:
            blocks[i] = word
    assert len(set(blocks)) == N
    return blocks


def decode(block):
    low = block & 7
    masks = (block >> 3) & 7
    orientation = (block >> 9) & 7
    # Input order of the earlier writer recipe is r,p,q,a,b,coin,side,spare,pole.
    return (
        (orientation & 1)
        | ((masks & 3) << 1)
        | ((orientation & 6) << 2)
        | (low << 5)
        | ((masks & 4) << 6)
    )


def selected(reply, setting):
    return sum(((reply[s] >> j) & 1) << j for j, s in enumerate(setting))


def detectors():
    native, _ = run_path(str(SOURCE.parent / "read.py"))["archive"]()
    choices = [
        s for s in product(range(3), repeat=4) if s.count(1) % 2 == s.count(2) % 2 == 0
    ]
    assert len(choices) == 21
    for axis, pole in product(C["AXES"], (0, 1)):
        replies = C["table"](native, axis, pole)
        for setting in choices:
            # At fixed split ticket, fixed masks and pole, vary only orientation.
            # Every string of the required parity occurs exactly once.
            counted = {}
            for ticket in range(8):
                for masks in range(8):
                    found = Counter(
                        selected(
                            replies[decode(ticket | (masks << 3) | (o << 9))], setting
                        )
                        for o in range(8)
                    )
                    assert len(found) == 8
                    assert len({b.bit_count() % 2 for b in found}) == 1
                    assert counted.setdefault(ticket, found) == found
    return C["table"](native, 1, 0)


def hits(signs, length):
    # Count overlapping windows with actual successors.
    v = 0
    n = 0
    mask = (1 << length) - 1
    for b in signs[: N + length - 1]:
        v = ((v << 1) | b) & mask
        n += int(v == mask)
    return n


def replay(row, blocks, replies):
    step = 3 * pow(READER["H"][0], -1, N) % N
    actual = [blocks[(p * step) % N] for p in READER["marks"](row, extra=6)]
    assert len(actual) == N + 6 and len(set(actual[:N])) == N
    # Thus each window of 6 tickets and each window of 3 tickets plus 3
    # orientations occurs exactly twice, including the measured continuation.
    assert all((a >> 3) == (b & 65535) for a, b in zip(actual, actual[1:]))
    words = [decode(w) for w in actual]
    assert Counter(words[:N]) == dict.fromkeys(range(512), 1024)
    m = [selected(r, (0, 0, 1, 1)) for r in replies]
    good = bytes(int(m[w].bit_count() % 2 == 0) for w in words)
    full = bytes(int(m[w] == 0) for w in words)
    values = []
    for bits, limit, rate in [(good, 6, F(5, 8)), (full, 3, F(5, 64))]:
        exact = hits(bits, limit)
        more = hits(bits, limit + 1)
        assert exact == N * rate**limit
        assert more != N * rate ** (limit + 1)
        values.append((exact, more))
    odd = [selected(r, (1, 0, 0, 0)).bit_count() % 2 for r in replies]
    z = [r[0].bit_count() % 2 for r in replies]
    assert all(odd[a] == ((b >> 5) & 1) for a, b in zip(words, words[1:]))
    pair = Counter((odd[a], z[b]) for a, b in zip(words[:N], words[1:]))
    assert pair == {(0, 1): N // 2, (1, 0): N // 4, (1, 1): N // 4}
    print(
        "L+ consecutive M positives at 6/7 and ++++ at 3/4", values, "VUUU+ then Z+ 0"
    )
    return values


def main():
    blocks = windows()
    replies = detectors()
    raw = decompress((SOURCE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == READER["DIGEST"]
    rows = json.loads(raw)
    assert len(rows) == 4
    a, *rest = [replay(row, blocks, replies) for row in rows]
    assert all(v == a for v in rest)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
