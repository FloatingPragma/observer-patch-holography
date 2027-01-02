"""Match the returned pulse at 11, the acknowledgement at 18 and the report at 0."""

from bisect import bisect_right
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RHYTHM = HERE.parents[2] / "openwave/anchor_test/full_opening/exits/rhythm"
C = run_path(str(RHYTHM / "clocks/read.py"))
X, D = C["X"], C["D"]
DIGEST = "437a493169d70778b413a13fc30d5a9081da0ecdf8132a4bc8bda74e130bd525"


def replay(hand, slots, prep, j, load, bid):
    """Rebuild all 38 books with signed intakes and the local grant cuts."""
    hand = X["RUN"](D, slots, hand, prep)[0]
    stock = [0, load] + [0] * 36
    credit = [0] * 38
    issued = [0] * 38
    pages = [bytearray() for _ in range(38)]
    reports, at_zero = [], []
    loaded = given = False
    lane = 1  # Only 1 has a surplus at launch.
    while issued[18] < 136 + 12 * j:
        assert stock[1] >= 3 and (not loaded or stock[0] >= 3)
        incoming = [set() for _ in range(39)]
        for u in range(lane, 38, 2):
            for _ in range(min(3, stock[u])):
                side = hand[u]
                incoming[D[u][side]].add(u)
                pages[u].append(248 + side)
                hand[u] = (side + 1) % 3
                stock[u] -= 1
                issued[u] += 1
        lane ^= 1
        for v in range(lane, 38, 2):
            for slot, u in enumerate(slots[v]):
                if u in incoming[v]:
                    credit[v] += 1
                    stock[v] += 1
                    pages[v].append(251 + slot)
                    # A direct report attains the newest possible credit of 11.
                    if v == 0 and u == 11:
                        at_zero.append([credit[v], credit[11]])
        if 11 in incoming[18]:
            reports.append([issued[18], credit[11]])
            if len(reports) == 51 + 5 * j + int(bid < 0):
                given = True
                stock[18] += abs(bid)
        if not loaded and credit[0] >= 2:
            loaded = True
            stock[0] += 264
    assert loaded and given
    return [{str(v): row.hex() for v, row in enumerate(pages)}, reports, at_zero]


def delivery_gaps(b, reports, j):
    """Three consecutive reports and a fourth check that allows endpoint ties."""
    sends, lower, upper = {}, {}, {}
    for n, count in ((45, 106), (46, 109), (47, 110), (51, 121)):
        index = n + 5 * j - 1
        send = b.sent[11][18][index]
        receipt = b.got[18][11][index]
        sends[n] = 3 * n + 15 * j
        assert send == b.ticks[11][sends[n] - 1]
        lower[n] = count + 12 * j
        upper[n] = lower[n] + 1
        assert reports[index][0] == lower[n]
        assert b.ticks[18][lower[n] - 1] < receipt < b.ticks[18][upper[n] - 1]
    assert sends[46] - sends[45] == sends[47] - sends[46] == 3
    assert lower[46] - upper[45] == upper[47] - lower[46] == 2
    # Uniform issue periods. Even a weak ordering forces lag variation.
    assert sends[51] - sends[47] == 4 * (sends[47] - sends[46])
    assert lower[51] - upper[47] - 4 * (upper[47] - lower[46]) == 2


def compare(slots, data, j, flip, bid):
    pages, reports, at_zero = data
    b = C["Books"](slots, pages)
    delivery_gaps(b, reports, j)
    k, reply = 51 + 5 * j, 42 + 4 * j
    x, y = 15 * j, 12 * j
    early = int(bid == 2)

    def issued(u, pos):
        return bisect_right(b.ticks[u], pos)

    def credit(u, pos):
        return pos - issued(u, pos)

    # Actual postings are numbered from one. Match both ends by direction and ordinal.
    s, t = b.sent[11][18][k - 1 : k + 1]
    r, a = b.got[18][11][k - 1 : k + 1]
    q = b.sent[18][11][reply - 1]
    h = b.got[11][18][reply - 1]
    assert s == 308 + 30 * j and s in b.scan(s - 1, s)
    assert issued(11, s) == 153 + x and credit(11, s) == 155 + x
    assert reports[k - 1][1] - reports[k - 2][1] == 5
    assert reports[k - 1] == [121 + y, 155 + x]
    assert r == 243 + 24 * j and credit(18, r) == 122 + y
    assert b.sent[18][11][reply - 2] < r < q and s < h
    assert issued(18, q) == 124 + y and credit(18, q) == 125 + y - 3 * early
    size = 1 + max(0, bid)
    assert [D[18][op - 248] for op in b.rows[18][r : r + size]] == [31, 17, 11][:size]
    assert b.rows[18][r + size] >= 251
    assert (q < a) == (h < t) == bool(early)
    assert issued(11, h) == 156 + x - early
    assert credit(11, h) - credit(11, s) == 3 - int(flip) - early

    # The next packet independently tells 18 whether 11 already got the return.
    assert issued(11, t) == 156 + x
    assert credit(11, t) == 156 + x + early
    assert reports[k] == [122 + y + max(0, bid), 156 + x + early]
    assert issued(18, a) == reports[k][0]
    assert credit(18, a) - credit(18, r) == 1 + 2 * int(flip)
    between = [slots[11][op - 251] for op in b.rows[11][s : t - 1] if op >= 251]
    assert sorted(between) == ([0, 18] if early else [0])

    # Observer 0 need not see the trigger at 18 or either of the return books.
    u, v = b.got[0][11][k : k + 2]
    assert at_zero[k] == [credit(0, u), 155 + x]
    assert at_zero[k + 1] == [credit(0, v), 158 + x - early]
    assert issued(0, u) == 220 + 21 * j
    assert issued(0, v) - issued(0, u) == 6 - 3 * early
    assert bisect_right(b.sent[0][11], v) - bisect_right(b.sent[0][11], u) == 2 - early


def check():
    raw = decompress((HERE / "pulse_return.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    starts = ((37,), (33, 37), (37, 33), (34, 37), (37, 34))
    count = 0
    for (flip, cold, rows), f in zip(json.loads(raw), (False, True), strict=True):
        assert flip == f
        slots, hand, _ = X["initial"](1744, f, cold)
        panel = product(starts, (0, 6), (264, 426), (0, 1, 2, -2))
        for (prep, j, load, bid, data), args in zip(rows, panel, strict=True):
            assert (tuple(prep), j, load, bid) == args
            assert replay(hand, slots, *args) == data
            compare(slots, data, j, f, bid)
            count += 1
    assert count == 160
    print(count, "returns checked at 11, 18 and 0")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
