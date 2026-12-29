"""Reconstruct local periods, matched contacts and remote clock reports."""

import gzip
from itertools import groupby
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
PRIMARY = ("blank", "forward", "backward")
LEVELS = {3: 2302, 4: 912, 202: 1338}


def load(name):
    return json.loads(gzip.decompress((HERE / f"{name}.json.gz").read_bytes()))


def bursts(words, slot):
    """Measure an issue group only once a receipt closes it."""
    credit = pilot = 0
    history = []
    for outgoing, block in groupby(words, lambda w: w < 3):
        part = list(block)
        if outgoing:
            assert all(y == (x + 1) % 3 for x, y in zip(part, part[1:]))
            history.append((len(part), credit, pilot))
        else:
            credit += len(part)
            pilot += part.count(3 + slot)
    if words[-1] < 3:
        history.pop()
    return history


def classify(history, start):
    sizes = [n for n, _, _ in history[start:start + 3]]
    if sizes == [2, 2, 2]:
        return "blank"
    if sorted(sizes) != [1, 2, 3]:
        return "other"
    return "forward" if sizes[(sizes.index(3) + 1) % 3] == 1 else "backward"


def repeats(history, k):
    n, credits, pilot = history[k]
    return history[k + 3] == (n, credits + 6, pilot + 2)


def match(row, books):
    ids, doors, slots = row["sites"], row["doors"], row["slots"]
    assert len(set(ids)) == len({tuple(n) for n in row["names"]}) == len(books) == 12
    assert ids[0] == LEVELS[row["level"]]
    for i, words in enumerate(books):
        assert words and max(words) < 6
        if i < 6:
            assert set(doors[i]) == {ids[(i-1) % 6], ids[(i+1) % 6], ids[i+6]}
        assert sorted(doors[i]) == sorted(slots[i])
        order = [w for w in words if w < 3]
        assert all(y == (x + 1) % 3 for x, y in zip(order, order[1:]))
        for side, v in enumerate(doors[i]):
            if v in ids:
                j = ids.index(v)
                peer_op = 3 + slots[j].index(ids[i])
                assert words.count(side) == books[j].count(peer_op)


def circuits(row):
    blank = list(map(bytes.fromhex, row["arms"]["blank"]))
    for label, saved in row["arms"].items():
        books = list(map(bytes.fromhex, saved))
        match(row, books)
        rings = [
            bursts(words, row["slots"][i].index(row["sites"][6+i]))
            for i, words in enumerate(books[:6])
        ]
        starts = sum(classify(v, 0) == label and all(repeats(v, k) for k in range(3))
                     for v in rings)
        signs = [classify(v, 1) for v in rings]
        if label in PRIMARY:
            assert starts == (6 if label == "blank" else 5)
            if label != "blank":
                assert [i for i, v in enumerate(rings) if classify(v, 0) != label] == [
                    4 if label == "forward" else 0
                ]
            assert signs == [label] * 6
            assert all(a[:80] == b[:80] for a, b in zip(books[6:], blank[6:]))
            first_failure = min(
                next((k for k in range(1, len(v)-3) if not repeats(v, k)), len(v)-3)
                for v in rings
            )
            yield label, starts, first_failure
        elif label == "both":
            assert all(classify(v, 2) == "backward" for v in rings)
        else:
            assert not any(signs == [x] * 6 for x in PRIMARY)


def confirm(stamps, credit):
    return next(i for i in range(2, len(stamps)+1, 2) if stamps[i-1] >= credit)


def exchanges(pair):
    for (local, remote), initial in zip((pair, pair[::-1]), (2, 6), strict=True):
        for d in (0, 6, 12):
            i = initial + d
            j = confirm(remote, i)
            yield i, j, confirm(local, j)


def compare(row, reports):
    ordinary = [(2, 10, 16), (6, 12, 20)]
    excited = [(2, 8, 16), (6, 10, 20)]
    for arm, pair in reports.items():
        for station, front in zip((9, 6), pair, strict=True):
            raw = bytes.fromhex(row["arms"][arm][station])
            assert len(front) == sum(w >= 3 for w in raw)
            assert all(i <= j for i, j in zip(front, front[1:]))
        actual = list(exchanges(pair))
        if arm in PRIMARY or arm == "both":
            table = ordinary if arm == "blank" else excited
            assert actual == [
                tuple(x+d for x in t) for t in table for d in (0, 6, 12)
            ]
        else:
            assert [actual[0], actual[3]] != excited
    return len(PRIMARY) * 6


def relay(row, arm, source, receiver_credit):
    """Last source receipt certified along the three specified directed links."""
    route = [source, (source + 1) % 6, (source + 2) % 6, 6 + (source + 2) % 6]
    books = [bytes.fromhex(w) for w in row["arms"][arm]]
    incoming = [i for i, w in enumerate(books[route[-1]]) if w >= 3]
    end = incoming[receiver_credit - 1] + 1
    for u, v in reversed(list(zip(route, route[1:]))):
        sent = row["doors"][u].index(row["sites"][v])
        received = 3 + row["slots"][v].index(row["sites"][u])
        ordinal = books[v].count(received, 0, end)
        if not ordinal:
            return 0
        issues = [i for i, w in enumerate(books[u]) if w == sent]
        end = issues[ordinal - 1]
    return sum(w >= 3 for w in books[source][:end])


def sign_and_work(row, data):
    sites = row["sites"]
    assert len(data["ledger"]) == 2
    expected_loss = {3: 2550, 4: 10200, 202: 6426}
    assert data["ledger"][0]["loss"] == expected_loss[row["level"]]
    for measured in data["ledger"]:
        fwd = [[sites[5], sites[0], -1]]
        back = [[sites[1], sites[2], 1]]
        assert measured["changes"] == {
            "forward": fwd, "backward": back, "both": sorted(fwd + back)
        }
    assert data["ledger"][1]["loss"] == data["ledger"][0]["loss"] + 1
    answers = {}
    assert set(data["reports"]) == set(row["arms"])
    for arm, pair in data["reports"].items():
        assert len(pair) == 2
        for seq in pair:
            assert len(seq) == 32 and seq == sorted(seq)
        answers[arm] = tuple(seq[2*i-1] for i, seq in enumerate(pair, 3))
    for arm, value in zip(PRIMARY, (2, 5, 4), strict=True):
        for i, seq in enumerate(data["reports"][arm], 3):
            for d in range(0, 19, 6):
                credit = 2*i + d
                assert seq[credit - 1] == value + d
                assert relay(row, arm, i, credit) == value + d
    assert answers == {
        "blank": (2, 2), "forward": (5, 5), "backward": (4, 4),
        "both": (4, 4), "load+": (5, 2), "hand+": (2, 3),
        "load-": (4, 4), "hand-": (5, 5),
    }


def encounter(row, measured):
    expected = {
        "blank": (0, 6, 12), "forward": (3, 9, 15),
        "backward": (2, 8, 14), "both": (3, 8, 14),
        "load+": (3, 9, 15), "hand+": (0, 7, 14),
        "load-": (2, 8, 14), "hand-": (2, 7, 13),
    }
    assert set(measured) == set(expected)
    for arm, seq in measured.items():
        assert len(seq) == 32 and seq == sorted(seq)
        assert tuple(seq[i-1] for i in (4, 10, 16)) == expected[arm]
        if arm in PRIMARY or arm == "both":
            assert relay(row, arm, 1, 4) == seq[3]


def verify(rows, reports, trials, joint):
    assert [(r["level"], r["phase"], r["reverse"]) for r in rows] == [
        (level, phase, rev) for level in LEVELS for phase in range(3)
        for rev in (False, True)
    ]
    limits, count = {}, 0
    for row, pair, trial, together in zip(rows, reports, trials, joint, strict=True):
        assert set(pair) == set(row["arms"]) == {
            *PRIMARY, "both", "load+", "load-", "hand+", "hand-"
        }
        for label, _, k in circuits(row):
            key = row["level"], row["phase"]
            assert limits.setdefault(key, k) == k
        count += compare(row, pair)
        sign_and_work(row, trial)
        encounter(row, together)
    return limits, count


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(verify(load("books"), load("reports"), load("sign"), load("joint")))
