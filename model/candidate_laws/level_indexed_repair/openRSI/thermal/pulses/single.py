"""Recover both grants from one meter's payer sequence. No dates within the probe."""

from pathlib import Path
from runpy import run_path

A = run_path(str(Path(__file__).with_name("admissions.py")))
S, D = A["S"], A["D"]
TRAIN = tuple(3 if i * i % 131 < 65 else 10 for i in range(1000))
LENGTH = {38: 216, 21: 234}
READ = {38: 209, 21: 197}
PAIRS = {38: (78, 138), 21: (72, 162)}
PREFIX = {38: ((0, 21), (19, 42)), 21: ((19, 1), (18, 2))}


def payers(v, word, reverse=False):
    """One bit per local receipt. A one means the opposite meter paid."""
    slot = 3 + S["SLOTS"][reverse, v].index(A["PEER"][v])
    return bytes(k == slot for k in word if k >= 3)


def counts(bits):
    p = sum(bits)
    return p, len(bits) - p


def amount(v, bits, before, after):
    """Return units admitted at 3 and 10, in that order."""
    p, q = counts(bits)
    x = 144 * p - 42 * q + before[0] - after[0]
    y = -64 * p + 62 * q + before[1] - after[1]
    assert x >= 0 and y >= 0 and x % 9 == y % 9 == 0
    return (x // 9, y // 9) if v == 38 else (y // 9, x // 9)


def decode(v, lookup, book, initial=None):
    """Only outer boundaries. A missing initial reading calls for a leading train."""
    n, k = LENGTH[v], READ[v]
    probes = 1
    if initial is None:
        probes += 1
        initial = lookup[book[:k]]
    assert len(book) >= probes * n
    last = lookup[book[-n:][:k]]
    x, y = amount(v, book, initial, last)
    return x - 604 * probes, y - 396 * probes


def graph(v):
    """Direct the finite proof from command zero, with the other launch in its orbit."""
    hands = [S["START"][0]]
    ids = {hands[0]: 0}
    error = [(0, 0)]
    edges = {3: [], 10: []}
    for i, h in enumerate(hands):
        for u in (3, 10):
            hand = dict(zip(D, h, strict=True))
            word = bytes(S["pay"](hand, u)[v])
            bits = payers(v, word)
            # Each grant has a single surplus. A meter issues once per receipt.
            assert all(x >= 3 for x in word[::2]) and all(x < 3 for x in word[1::2])
            assert len(word) == 2 * len(bits)
            other = dict(zip(D, h, strict=True))
            assert (
                payers(v, S["pay"](other, u, True)[v], True) == bits and other == hand
            )
            nxt = tuple(hand.values())
            p, q = counts(bits)
            x, y = error[i]
            val = (
                x + 144 * p - 42 * q - 9 * (u == A["X"][v]),
                y - 64 * p + 62 * q - 9 * (u != A["X"][v]),
            )
            if nxt not in ids:
                ids[nxt] = len(hands)
                hands.append(nxt)
                error.append(val)
            j = ids[nxt]
            assert error[j] == val
            edges[u].append((j, bits))
    assert len(hands) == len(set(error)) == 2080
    roots = [ids[h] for h in S["START"]]
    seen = {roots[1]}
    todo = list(seen)
    for i in todo:
        for u in edges:
            j, _ = edges[u][i]
            if j not in seen:
                seen.add(j)
                todo.append(j)
    assert len(seen) == len(hands)
    return edges, error, [error[i] for i in roots]


def table(v):
    edges, error, initial = graph(v)

    def play(i, grants):
        bits = bytearray()
        for u in grants:
            i, w = edges[u][i]
            bits.extend(w)
        return i, bytes(bits)

    # Use the exact period to reuse each 131-step path.
    block = TRAIN[:131]
    tail = TRAIN[7 * 131 :]
    assert TRAIN == block * 7 + tail
    assert (TRAIN.count(3), TRAIN.count(10)) == (604, 396)
    paths = [play(i, block) for i in range(len(error))]
    k = READ[v]
    lookup = {}
    for i, before in enumerate(error):
        j = i
        out = bytearray()
        for _ in range(7):
            j, w = paths[j]
            out.extend(w)
        j, w = play(j, tail)
        bits = bytes(out) + w
        assert i == j and len(bits) == LENGTH[v] and counts(bits) == PAIRS[v]
        assert amount(v, bits, before, error[j]) == (604, 396)
        lookup[bits[:k]] = before
    assert len(lookup) == 2080
    # No single-donor train distinguishes all starts, whatever its length.
    for u, paths in edges.items():
        assert len({j for j, _ in paths}) == len(error)
        assert sum(not w for _, w in paths) == (1771 if u == A["X"][v] else 1612)
    # One response reduced to counts cannot work for ANY prescribed train.
    x = A["X"][v]
    assert max(len(play(i, [x] * 14)[1]) for i in range(len(error))) == 4
    assert any(not play(i, [x] * 14)[1] for i in range(len(error)))
    return lookup, initial


def last_bit(v, cmd, h, rev):
    """Explicit collision one receipt earlier, on both intake priorities."""
    x, y = PREFIX[v][cmd]
    left = dict(zip(D, h, strict=True))
    A["write"](left, [3] * x + [10] * y, v, rev)
    right = left.copy()
    assert not A["write"](right, [3], v, rev)
    a, b = (A["write"](hand, TRAIN, v, rev) for hand in (left, right))
    n = 2 * (READ[v] - 1)
    assert a[:n] == b[:n] and a[n] != b[n] and min(a[n], b[n]) >= 3


def check():
    for v in (38, 21):
        lookup, initial = table(v)
        assert initial == [(0, 0), (-9, 9) if v == 38 else (9, -9)]
        for cmd, h in enumerate(S["START"]):
            for rev in (False, True):
                last_bit(v, cmd, h, rev)

                def run(hand, program, v=v, rev=rev):
                    return payers(v, A["write"](hand, program, v, rev), rev)

                for leading in (False, True):
                    hand = dict(zip(D, h, strict=True))
                    known = initial[cmd]
                    if leading:
                        run(hand, [10] * 41 + [3] * 7)
                        known = None
                    for seq in ((), (3, 10, 3), (10,) * 17 + (3,) * 102):
                        current = hand.copy()
                        tape = run(current, TRAIN) if leading else b""
                        exposure = run(current, seq)
                        report = run(current, TRAIN)
                        assert decode(v, lookup, tape + exposure + report, known) == (
                            seq.count(3),
                            seq.count(10),
                        )
        print(
            "Meter",
            v,
            "distinct prefixes",
            len(lookup),
            "receipts read",
            READ[v],
            "of",
            LENGTH[v],
            "same counts",
            PAIRS[v],
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
