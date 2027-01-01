"""Read two local signals and match their original messages at observer 0."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
PATTERN = {3: "21212", 5: "211211111121111211111211111121112"}
INDEX = {3: 1, 5: 11}
PERIOD = {3: 1919, 5: 5445}
END = 26311


def intakes(word, bound):
    blocks = [bytes(g) for _, g in groupby(word, lambda x: x >= 3)]
    assert not word or word[0] >= 3
    if bound is None:
        return blocks[::2]
    assert len(blocks) >= 2 * bound
    result = list(zip(blocks[: 2 * bound : 2], blocks[1 : 2 * bound : 2], strict=True))
    assert all(1 <= len(i) == len(o) <= 3 for i, o in result)
    return result


def signals(trial):
    found = {}
    for u, j in INDEX.items():
        word = bytes.fromhex(trial["words"][j])
        size = "".join(str(len(i)) for i, _ in intakes(word, END))
        pat = PATTERN[u]
        hits = [i for i in range(len(pat), END + 1) if size[i - len(pat) : i] == pat]
        t = PERIOD[u]
        assert hits == list(range({3: 1269, 5: 3181}[u], END + 1, t))
        assert size[1:-t] == size[1 + t :]
        assert sum(size.startswith(pat[1:], i) for i in range(1, t + 1)) == 6
        found[u] = hits
    return found


def tests(hits):
    return {(g, u) for u, marks in hits.items() for g in [0, *marks, marks[0] + 1]} | {
        (445, 3)
    }


def replies(trial, row):
    # Identify dates of each incoming branch payment solely in 0's own book.
    credit = debit = 0
    received = {u: [] for u in INDEX}
    for x in bytes.fromhex(trial["words"][0]):
        if x < 3:
            debit += 1
        else:
            credit += 1
            u = row["order"][0][x - 3]
            if u in INDEX:
                received[u].append((debit, credit))
    return received


def check(trial, row, purchases):
    marks = signals(trial)
    received = replies(trial, row)
    appointments = {}
    delivered = {}
    for u, j in INDEX.items():
        assert row["ids"][j] == u
        word = bytes.fromhex(trial["words"][j])
        turns = intakes(word, END)
        slot = row["order"][j].index(0) + 3
        assert row["near"][j][2] == 0
        appointments[0, u] = 0
        delivered[u] = []
        credit = position = returns = 0
        for g, (incoming, outgoing) in enumerate(turns, 1):
            # Each intake includes one new payment from 0. Match by ordinal.
            assert incoming.count(slot) == 1
            credit += len(incoming)
            position += len(incoming)
            appointments[g, u] = position
            position += len(outgoing)
            if g in marks[u]:
                assert outgoing == bytes((1, 2))
                sent, heard = received[u][returns]
                assert sent == 3 * g
                delivered[u].append((credit, heard))
            returns += outgoing.count(2)
        cc, at_zero = zip(*delivered[u])
        assert set(b - a for a, b in zip(cc, cc[1:])) == {3: {2583}, 5: {6432}}[u]
        print(u, "sender credits", cc, "receiver credits", at_zero)
    assert len(marks[3][1:-1]) - 1 == 11 and len(marks[5]) - 1 == 4
    left, right = delivered[3][1][1], delivered[3][-2][1]
    assert (left, right) == (3748 + int(row["reverse"]), 28568)
    assert (delivered[5][0][1], delivered[5][-1][1]) == (3740, 29348)
    assert delivered[5][0][1] < left < right < delivered[5][-1][1]
    assert len(purchases) == len(tests(marks)) == 24
    assert {(p["group"], p["u"]) for p in purchases} == tests(marks)
    costs = Counter()
    for p in purchases:
        u, g = p["u"], p["group"]
        j = INDEX[u]
        assert appointments[g, u] == p["cut"]
        start = next(v for v in bytes.fromhex(trial["words"][j])[p["cut"] :] if v < 3)
        paid = bytes((start, (start + 1) % 3, (start + 2) % 3))
        assert start < 3
        pages = {str(u): paid.hex()}
        for k in paid:
            v = row["near"][j][k]
            if v == row["sink"]:
                continue
            door = row["order"][row["ids"].index(v)].index(u)
            pages[str(v)] = bytes([3 + door]).hex()
        assert pages == p["pages"]
        cost = 1 if g in marks[u] else 3 if g == 0 else 0 if g == 445 else 2
        assert p["bids"] == [0] * (3 - cost) + [1] * cost
        costs[cost] += 1
    assert costs == Counter({0: 1, 1: 19, 2: 2, 3: 2})
    print("Fresh grants needed", costs)


def moves():
    # Separate pulse records. The predicted shifts come from the prior
    # payment account, not from fitting the intake-size strings.
    raw = decompress((BASE / "phases.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == (
        "56bf273a4f58a0273e46d789d6a8587c29c1773c9274d9dc7b6a76b699353556"
    )
    prior = {(75, 1): 2593, (29, 1): 4409, (46, 1): 2781, (27, 3): 2781, (27, 1): None}
    rows = json.loads(raw)
    assert len(rows) == 2
    for trials in rows:
        assert len(trials) == len(prior)
        seen = {}
        for trial in trials:
            key = trial["u"], trial["grant"]
            word = bytes.fromhex(trial["words"][11])
            turns = intakes(word, 21445)
            size = "".join(str(len(i)) for i, _ in turns)
            marks = [
                j
                for j in range(16001, 21446)
                if size[j - len(PATTERN[5]) : j] == PATTERN[5]
            ]
            s = prior[key]
            assert marks == ([] if s is None else [16001 + (3181 - s - 16001) % 5445])
            assert all(turns[j - 1][1] == bytes((1, 2)) for j in marks)
            seen[key] = marks
        assert seen.keys() == prior.keys()
        print("Shifted marks", seen)


def main():
    raw = (HERE / "bills.json").read_bytes()
    assert sha256(raw).hexdigest() == (
        "13a4b75b2cb5e71ab675a24611cda75706a0619bfe3705dcf02bdc2909d352c6"
    )
    parents = json.loads(decompress((BASE.parent / "late.json.gz").read_bytes()))
    prior = decompress((BASE / "held.json.gz").read_bytes())
    assert sha256(prior).hexdigest() == (
        "65fcead34626483ac2e4a2ecf882bc8564e718257a01bbbb0d6afc1f6381e7c9"
    )
    for rev, pair, bills in zip(
        (False, True), json.loads(prior), json.loads(raw), strict=True
    ):
        row = next(r for r in parents if r["reverse"] == rev)
        check(pair[0], row, bills)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
    moves()
