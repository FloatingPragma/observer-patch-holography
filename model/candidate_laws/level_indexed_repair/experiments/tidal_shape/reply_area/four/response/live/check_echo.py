"""Two-contact readings on whole small spheres and a bounded Level 202 patch."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import accumulate, groupby
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def direct(row, test):
    _, _, _, _, b, _ = row["key"]
    tape, delta = test["s"]
    marks = list(accumulate(delta))
    items = bytes.fromhex(tape)
    pay = [i for i, t in enumerate(items) if t % 8 < 3]
    assert len(pay) >= 7
    cut = pay[6]
    prefix = items[:cut]
    dates = []
    replies = []
    n = 0
    slots = []
    for i, t in enumerate(items):
        if t % 8 >= 3:
            if row["peers"][0][t % 8-3] == b:
                dates.append(marks[n])
                slots.append(i - n)
                if pay[5] < i < cut:
                    replies.append(marks[n])
            n += 1
    assert len(replies) <= 1 and n == len(marks)
    return (prefix, marks[:cut - 6]), (replies[0] if replies else 0), dates, slots


def later(row):
    """Use only the aimed C and B books. The ordinal and target precede the test."""
    _, _, _, s, b, c = row["key"]
    first = row["runs"][0]
    turns = 0
    for paid, g in groupby(bytes.fromhex(first["c"]), key=lambda w: w % 8 < 3):
        if paid:
            whole, tail = divmod(len(list(g)), 3)
            turns += whole
            if tail:
                break
    else:
        return "no partial", 0, 0
    doors = row["doors"][1]
    sent = received = from_c = to_s = 0
    for paid, g in groupby(bytes.fromhex(first["b"][0]), key=lambda w: w % 8 < 3):
        block = [t % 8 for t in g]
        if paid:
            sent += len(block)
            to_s += sum(doors[d] == s for d in block)
            continue
        received += len(block)
        from_c += sum(row["peers"][1][j-3] == c for j in block)
        if from_c == turns + 1:
            excess = 3 + received - sent
            offset = (doors.index(s) - doors.index(c) - sent) % 3
            if offset >= min(3, excess):
                return "neither", to_s, received
            if offset >= min(3, excess - 1):
                return "lost", to_s, received
            return "both", to_s, received
    raise AssertionError("C payment missing on B")


def verify_registration(row, test):
    """Match the two direct payment lists to the marks on the opposite books."""
    for x, y, i, j in [("s", "b", 0, 1), ("b", "s", 1, 0)]:
        sender, recipient = row["key"][3+i], row["key"][3+j]
        sent, received = [], []
        count = 0
        for word in bytes.fromhex(test[x][0]):
            d = word % 8
            if d >= 3:
                count += 1
            elif row["doors"][i][d] == recipient:
                sent.append(count)
        incoming = [row["peers"][j][w % 8 - 3] for w in bytes.fromhex(test[y][0]) if w % 8 >= 3]
        for peer, t in zip(incoming, accumulate(test[y][1]), strict=True):
            if peer == sender:
                received.append(t)
        assert sent == received


def check(name, digest):
    raw = decompress((HERE / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == digest
    counts = Counter()
    for row in json.loads(raw):
        level, rev, stock, s, b, c = row["key"]
        assert row["address"][0][1] == s
        before, after = row["runs"]
        for turn, test in enumerate((before, after)):
            verify_registration(row, test)
            assert row["doors"][1][next(w % 8 for w in bytes.fromhex(test["b"][0]) if w % 8 < 3)] == c
            start = next(w % 8 for w in bytes.fromhex(test["c"]) if w % 8 < 3)
            assert row["doors"][2][(start-turn) % 3] == b
        a, x, p, u = direct(row, before)
        d, y, q, v = direct(row, after)
        if stock == 1:
            doors = row["doors"][1]
            assert x == 3 and y == (2 if doors[(doors.index(c)+1) % 3] == s else 0)
            counts["quiet"] += 1
            continue
        assert stock == 4 and a == d and x == y == 6
        outcome, k, t = later(row)
        assert p[:k] == q[:k] and u[:k] == v[:k]
        if outcome == "both":
            assert p[k] == t and q[k] == t-1 and u[k] == v[k]
        if outcome == "lost":
            assert p[k] == t
            paid = [i for i, w in enumerate(bytes.fromhex(before["s"][0])) if w % 8 < 3]
            assert 0 < u[k] < len(paid)
            # At least one other payer keeps the intake visible.
            assert paid[u[k]] - paid[u[k]-1] >= 3 and u[k] not in v
        assert before["s"] != after["s"]
        counts[outcome] += 1
    return counts


def run():
    assert check("returns", "0f4c43305a6444c454b2aaa55f0b3c69038119b4b419b699bed9676d423e69a0") == (
        Counter(quiet=96, both=70, lost=24, neither=2))
    assert check("transfer", "572e7fc2d059857f572a7db7265e262d2f3395cab416e9b358e12d296aeb7886") == (
        Counter(both=35, lost=13))
    print("The 48 new pairs gave 35 predicted dates and 13 predicted missing replies.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run()
