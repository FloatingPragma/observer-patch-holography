"""Read causal returns and the outlet census without a simulator or phase search."""

from array import array
from bisect import bisect_left
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "check.py"))
READER = BASE["READER"]
PARENT = READER["PARENTS"]
N = BASE["N"]
FIRST = READER["FIRST"]
WAIT = json.loads((HERE / "waits.json").read_bytes())
LAST = 161591
END = FIRST + N + LAST
# Single round min and max, first worst start, double round min and max, first worst start.
EXPECTED = [
    (87, 610, 999, 610, 1203, 2182),
    (86, 609, 999, 609, 1202, 2182),
    (89, 615, 49461, 613, 1207, 42954),
    (90, 616, 49461, 614, 1208, 42954),
]


def folded(books, near, order):
    """How many arrivals from the parent have reached every descendant and returned?"""

    def walk(i, parent):
        children = [j for j, p in enumerate(PARENT, 1) if p == i and j != 21]
        replies = {j: iter(walk(j, i)) for j in children}
        sent = {j: array("I", [0]) for j in children}
        heard = {j: 0 for j in children}
        result = array("I", [0]) if not i else array("I")
        arrivals = 0
        for b in books[i]:
            if b < 3:
                j = near[i][b]
                if j == parent:
                    if i:
                        result.append(min(heard.values()) if heard else arrivals)
                elif j != 22:
                    sent[j].append(arrivals)
            else:
                j = order[i][b - 3]
                if j == parent:
                    arrivals += 1
                    if not i:
                        result.append(min(heard.values()))
                else:
                    heard[j] = sent[j][next(replies[j])]
        assert all(next(it, None) is None for it in replies.values())
        return result

    return walk(0, 21)


def stamps(path, books, near, order):
    """Deliver every receipt count along one path in either direction."""
    carried = None
    for k, i in enumerate(path):
        write = near[i].index(path[k + 1]) if k + 1 < len(path) else None
        receive = 3 + order[i].index(path[k - 1]) if k else None
        latest = 0
        out = array("I")
        for b in books[i]:
            if b >= 3:
                if not k:
                    latest += 1
                elif b == receive:
                    latest = next(carried)
                if write is None:
                    out.append(latest)
            elif b == write:
                out.append(latest)
        if k:
            assert next(carried, None) is None
        carried = iter(out)
    return out


def digest(a):
    assert a.itemsize == 4
    if sys.byteorder != "little":
        a = a[:]
        a.byteswap()
    return sha256(a.tobytes()).hexdigest()


def timing(row, hashes, expected):
    books, near, order = READER["words"](row, 1_760_000)
    trip = folded(books, near, order)
    path = [0, 1, 5, 6, 8, 9]
    at_zero = stamps(path[::-1], books, near, order)
    at_peer = stamps(path, books, near, order)
    assert [digest(at_zero), digest(at_peer)] == hashes
    # At each feeder receipt convert the latest peer credit back to a credit at zero.
    credits = array("I", [0])
    slot = order[0].index(21) + 3
    c = 0
    for b in books[0]:
        if b >= 3:
            c += 1
            if b == slot:
                credits.append(c)
    assert len(trip) == len(credits) == 693866
    echo = array("I", [0])
    for c in credits[1:]:
        f = at_zero[c - 1]
        echo.append(at_peer[f - 1] if f else 0)
    assert all(credits[n] <= e for n, e in zip(trip, echo, strict=True))
    assert all(a <= b for a, b in zip(trip, trip[1:]))
    assert all(a <= b for a, b in zip(echo, echo[1:]))
    one = array("I")
    two = array("I")
    solo = array("I")
    for n in range(FIRST, END):
        r = bisect_left(trip, n)
        s = bisect_left(trip, r)
        assert n < r < s < len(trip)
        one.append(r - n)
        two.append(s - n)
        solo.append(bisect_left(echo, credits[n]) - n)
    stats = (
        min(one),
        max(one),
        FIRST + one.index(max(one)),
        min(two),
        max(two),
        FIRST + two.index(max(two)),
    )
    assert stats == expected
    assert min(one) > BASE["GAPS"]["0"] == BASE["GAPS"]["1"] == 1
    assert (min(solo), max(solo)) == {
        (2, False): (7, 246),
        (2, True): (6, 245),
        (202, False): (7, 244),
        (202, True): (8, 245),
    }[row["level"], row["reverse_priority"]]
    print("Peer", row["ids"][9], min(solo), max(solo), "all", stats, flush=True)


def runs(outlet, rule, depth):
    gaps = [0] + [rule[bin(i)[3:]] for i in range(1, 2**depth)]
    counts = [0] * (2 ** (depth + 1))
    fourth = [0] * 16
    by_history = [0] * 8
    positive = bytes(int(u.bit_count() % 2 == 0) for u in range(16))
    for start in range(N):
        idx = start
        h = 1
        for d in range(depth):
            idx += gaps[h]
            u = outlet[idx]
            if d == 3:
                fourth[u] += 1
                by_history[h - 8] += (u >> 1) & 1
            h = 2 * h + positive[u]
        counts[h] += 1
    for h in range((1 << depth) - 1, 0, -1):
        counts[h] = counts[2 * h] + counts[2 * h + 1]
        assert counts[h] > 0 and abs(4 * counts[2 * h + 1] - counts[h]) == (
            8 if h >= 256 else 0
        )
    assert counts[1] == N
    if depth == 9:
        assert by_history == [110592, 36864, 36864, 18432, 36864, 12288, 12288, 6144]
        assert all(
            abs(counts[k] - 2 * 3 ** (10 - k.bit_count())) == 2
            for k in range(512, 1024)
        )
    return [sum(n for u, n in enumerate(fourth) if u & (1 << j)) for j in range(4)]


def main():
    assert len(WAIT) == 511 and WAIT[""] == 0
    assert min(v for k, v in WAIT.items() if k) == 1233
    assert max(sum(WAIT[k[:d]] for d in range(len(k) + 1)) for k in WAIT) == LAST
    assert len(set(WAIT[k] for k in WAIT if len(k) == 1)) == 1
    assert len(set(WAIT[k] for k in WAIT if len(k) == 2)) == 1
    assert [WAIT[bin(h)[3:]] for h in range(2, 16)] == [1233] * 2 + [1376] * 4 + [
        1339,
        1239,
        1239,
        1240,
    ] * 2
    native, _ = run_path(str(BASE["STREAM"].parent / "read.py"))["archive"]()
    response = bytes(u for u, _, _ in BASE["FIX"]["SOURCE"]["table"](native, 1, 0))
    raw = decompress((HERE.parent / "long.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == BASE["LONG"]
    hashes = json.loads((HERE / "marks.json").read_bytes())
    for row, pair, expected in zip(json.loads(raw), hashes, EXPECTED, strict=True):
        print(row["level"], row["reverse_priority"], flush=True)
        timing(row, pair, expected)
        phases = READER["marks"](row, extra=LAST, deposit=1_760_000)
        assert len(phases) == N + LAST and len(set(phases[:N])) == N
        outlet = bytes(response[(p >> (10 if p & 1 else 1)) & 511] for p in phases)
        assert [sum((u >> i) & 1 for u in outlet[:N]) for i in range(4)] == [N // 2] * 4
        assert runs(outlet, BASE["GAPS"], 4) == [262144, 258560, 261632, 262144]
        assert runs(outlet, WAIT, 9) == [262144, 270336, 262144, 262144]
    print(
        "Every start has time for two returns. B reads mask 7 on 270336 fourth trials."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
