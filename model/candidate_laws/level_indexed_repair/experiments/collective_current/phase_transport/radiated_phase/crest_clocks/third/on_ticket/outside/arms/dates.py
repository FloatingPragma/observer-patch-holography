"""Evaluate the frozen arrival predictions, including the early copies."""

from collections import Counter
import gzip
import json
import lzma
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READER = run_path(str(HERE / "beat_read.py"))
Receiver = READER["Receiver"]
LAB = READER["LAB"]
F, R = LAB["F"], LAB["R"]
WEST, EAST = 63206, 62725
ROUTES = ((63112, 63201, WEST), (R, 62739, 62748, EAST))
PREDICTED = {
    F: ((18, 22), (18, 22), (19, 23)),
    WEST: ((20, 24), (20, 24), (20, 24)),
    EAST: ((17, 21), (19, 23), (21, 25)),
}


def arrivals(book):
    """First payers seen locally, even if a different copy arrives later."""
    _, order, word = book
    seen = {}
    receiving = False
    intake = credit = 0
    for j, t in enumerate(word, 1):
        mask, op = divmod(t, 8)
        assert op < 6
        if op >= 3:
            intake += int(not receiving)
            credit += 1
            for bit in (1, 2, 4, 8):
                if mask & bit:
                    seen.setdefault(bit, (intake, order[op - 3], j, credit))
        receiving = op >= 3
    return seen


def stripped(row):
    panel = {}
    for u in map(int, row["books"]):
        near, order, word = LAB["book"](row, u)
        panel[u] = near, order, bytes(t % 8 for t in word)
    return panel


def verify_routes(row):
    plain = stripped(row)
    assert not row["authored"]
    assert plain == {u: LAB["book"](row, u) for u in plain}
    central = Receiver({u: plain[u] for u in (F, *plain[F][0])})
    payments = ((1, 3, 15, 16, 19), (1, 3, 15, 17, 19))
    for side, route in enumerate(ROUTES):
        local = Receiver(LAB["arm"](row, side))
        clock = route[-1]
        for n, i in zip((1, 2, 8, 9, 10), payments[side], strict=True):
            assert central.issue[F, i][route[0]] == n
            assert local.follow(route, n) == i + 1 + side
        assert all(list(local.replies(clock, i))
                   for i in range(side + 2, 26 if clock == WEST else 25))
    # Price the starts of the same intakes with the raw receipt counter.
    w = plain[WEST][2]
    credits = [sum(t >= 3 for t in w[:j + 1]) for j, t in enumerate(w)
               if t >= 3 and (not j or w[j - 1] < 3)]
    assert [credits[i-1] for i in (2, 4, 16, 17, 20)] == [2, 5, 23, 25, 29]
    assert all(list(central.replies(F, i)) for i in range(1, 24))
    return plain


def check():
    rows = json.loads(lzma.decompress((HERE / "dates.json.xz").read_bytes()))
    flights = json.loads(gzip.decompress((HERE / "flights.json.gz").read_bytes()))
    assert set(rows) == {f"{r}/{v}" for r in (48, 52, 56, 60, 68, 72) for v in (0, 1)}
    for key, group in rows.items():
        plain = verify_routes(group["plain"])
        if key in flights:
            for u in set(plain) - {62832}:
                assert LAB["book"](flights[key], u) == plain[u]
        errors = Counter()
        for setting, wait in enumerate(("prompt", "pilot", "period")):
            row = group[wait]
            assert stripped(row) == plain
            assert row["arms"] == group["plain"]["arms"]
            assert [(u, t) for u, bit, t in row["authored"] if bit in (1, 2)] == [(F, 45), (F, 57)]
            assert [sum(x >= 3 and (not j or plain[F][2][j-1] < 3)
                        for j, x in enumerate(plain[F][2][:end])) for end in (45, 57)] == [15, 19]
            for u in (F, WEST, EAST):
                seen = arrivals(LAB["book"](row, u))
                assert set(seen) == {1, 2, 4, 8}
                if u != F:
                    assert [seen[t][0] for t in (1, 2)] == ([16, 20] if u == WEST else [17, 21])
                for j, bit in enumerate((4, 8)):
                    if seen[bit][0] != PREDICTED[u][setting][j]:
                        errors[u, wait, bit, seen[bit][:2]] += 1
        assert errors == Counter({
            (WEST, "prompt", 4, (18, 63205)): 1, (WEST, "prompt", 8, (22, 63205)): 1,
            (WEST, "period", 8, (26, 63201)): 1, (F, "period", 8, (24, R)): 1,
        })
    print("All 12 sets agree. Per set all 12 remote request dates and 14/18 reply dates matched.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
