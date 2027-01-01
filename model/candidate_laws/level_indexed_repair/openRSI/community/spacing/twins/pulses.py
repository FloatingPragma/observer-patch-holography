"""Replay the paired three-unit pulses against complete native book digests."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CHECK = run_path(str(HERE / "check.py"))
R = CHECK["BASE"]["READER"]
N, H, P = R["N"], R["H"], R["PARENTS"]
OFFERS = {"A": (3, 3, 8), "B": (1, 2, 17)}
FIRST_1478 = [1, 1, 0, 0, 1, 2, 2, 1, 2, 1, 0, 1, 1, 2, 0, 1, 2, 0, 2, 2, 1, 1]
EXPECTED = [
    (12809, 13858, 31539, 17682, 6630, 2211),
    (12808, 13857, 31539, 17683, 6630, 2211),
    (12811, 13893, 31540, 17648, 6618, 2206),
    (12812, 13894, 31540, 17647, 6617, 2206),
    (12805, 13844, 31539, 17696, 6638, 2210),
]


def release(row, offer, digest):
    ids = row["ids"]
    pending = Counter(offer)
    at = {}
    credit = [0] * 22
    held = [0] * 22
    held[21] = 80000
    books = [bytearray() for _ in ids]
    hand = row["first"][:]
    doors = [[(ids.index(v) if v in ids else 22) for v in r] for r in row["near"]]
    lanes = [[i for i, u in enumerate(ids) if u % 2 == p] for p in (0, 1)]
    sink = 0
    lane = 0
    while any(held):
        incoming = {}
        for i in lanes[lane]:
            for _ in range(min(3, held[i])):
                j = doors[i][hand[i]]
                books[i].append(hand[i])
                hand[i] = (hand[i] + 1) % 3
                held[i] -= 1
                if j < 22:
                    incoming.setdefault(j, []).append(3 + row["order"][j].index(ids[i]))
                else:
                    sink += 1
        for j, receipts in incoming.items():
            books[j].extend(sorted(receipts))
            held[j] += len(receipts)
            credit[j] += len(receipts)
            if j in pending and credit[j] >= 520:
                assert credit[j] - len(receipts) < 520
                at[str(ids[j])] = len(books[j])
                held[j] += pending.pop(j)
        lane = 1 - lane
    assert not pending and sink == 80003
    payload = json.dumps(
        [at, [w.hex() for w in books]], sort_keys=True, separators=(",", ":")
    ).encode()
    assert sha256(payload).hexdigest() == digest
    return books, at


def signed(row, k, digest):
    w, at = release(row, OFFERS[k], digest)
    ids = row["ids"]
    near = row["near"]
    order = row["order"]

    def addr(u):
        return ids.index(u) if u in ids else 22

    first = row["first"]
    total = 0
    for i in range(21):
        a, b, c = map(addr, near[i])
        assert 3 * H[i] - H[a] - H[b] - H[c] == 43 * N * (i == 0)
        total += (H[i] - H[a], H[c] - H[i], 0)[(first[i] - 1) % 3]

    # register latest arrival time in 0's causal past by forwarding from the trigger
    def to_root(i, j):
        while i:
            p = P[i - 1]
            target = near[i].index(ids[p])
            card = w[i].count(target, 0, j)
            sym = bytes([3 + order[p].index(ids[i])])
            assert w[i].find(bytes([target]), j) >= j
            pos = -1
            for _ in range(card + 1):
                pos = w[p].index(sym, pos + 1)
            i, j = p, pos + 1
        return w[0].count(3 + order[0].index(7), 0, j) + 1

    ready = max(to_root(ids.index(int(u)), j) for u, j in at.items())
    counts = Counter(OFFERS[k])
    for i, word in enumerate(w):
        assert sum(word.count(j) for j in range(3)) * 2 - len(word) == (
            80000 if i == 21 else counts[i]
        )
    delta = sum(H[i] * n for i, n in counts.items()) % N
    assert delta == {"A": 71526, "B": 464742}[k]
    return total % N, ready, delta, w[0].count(3 + order[0].index(7))


def compare(row, digests, table):
    a, t, x, m = signed(row, "A", digests[0])
    b, u, y, n = signed(row, "B", digests[1])
    assert a == b and (y - x) % N == 3 * N // 4
    lo = max(t, u)
    end = min(m, n)
    flags = []
    for i in range(lo, end + 1):
        s = (a + H[0] * i + x) % N
        p = table[CHECK["word"](s)]
        q = table[CHECK["word"]((s + y - x) % N)]
        diff = tuple(left ^ right for left, right in zip(p, q, strict=True))
        assert diff == ((0, 4, 3) if CHECK["change"](s) else (0, 0, 0))
        flags.append(int(diff[1] != 0))
    assert all(any(flags[i : i + 4]) for i in range(len(flags) - 3))
    return (
        t,
        u,
        end,
        len(flags),
        sum(flags),
        sum(not any(flags[i : i + 3]) for i in range(len(flags) - 2)),
    )


def main():
    table = CHECK["detector"]()
    raw = decompress((HERE.parent / "adaptive/long.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == CHECK["BASE"]["LONG"]
    rows = json.loads(raw)
    rows.append(dict(rows[2], first=FIRST_1478))
    hashes = json.loads((HERE / "digests.json").read_bytes())
    for row, pair, expected in zip(rows, hashes, EXPECTED, strict=True):
        result = compare(row, pair, table)
        print(row["level"], row["reverse_priority"], result, flush=True)
        assert result == expected


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
