"""Reconstruct the two catcher pages and independently check a live meeting."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
VERTEX = run_path(str(HERE.parent / "read.py"))
BASE = VERTEX["standard"]


def load(path):
    with gzip.open(path) as data:
        return json.load(data)


def recover(rows, axis, guard, incoming, outgoing):
    # Replay only each worker's own order and the ordinals on the matched contacts.
    words = {int(i): bytes.fromhex(row[0]) for i, row in rows.items()}
    labels = [0] * 6 + [guard] * 6 + [0] * 12
    labels[axis], labels[axis + 3] = 1, 2
    positions, credits = Counter(), Counter()
    sent, heard = Counter(), Counter()
    deliveries, pages = {}, {}
    waiting = sum(map(len, words.values()))
    while waiting:
        progress = 0
        for i, word in words.items():
            while positions[i] < len(word):
                op = word[positions[i]] % 8
                ink = word[positions[i]] // 8
                if op < 3:
                    j = outgoing[i][op]
                    link = i, j
                    assert ink == labels[i]
                    deliveries[i, j, sent[link]] = ink, pages.get(i)
                    sent[link] += 1
                else:
                    j = incoming[i][op - 3]
                    link = j, i
                    receipt = j, i, heard[link]
                    if receipt not in deliveries:
                        break
                    tag, copy = deliveries[receipt]
                    assert ink == tag
                    heard[link] += 1
                    credits[i] += 1
                    joined = labels[i] | ink
                    if labels[i] != joined == 3:
                        assert i not in pages
                        pages[i] = (i, credits[i])
                    labels[i] = joined
                    if copy is not None:
                        pages.setdefault(i, copy)
                positions[i] += 1
                progress += 1
        assert progress, "unmatched ticket in local journals"
        waiting -= progress
    assert sent == heard
    for i in words:
        saved = rows[str(i)][1]
        assert pages.get(i) == (tuple(saved) if saved is not None else None)
    ends = sorted(i for i in words if 6 <= i < 12)
    assert len(ends) == 2 and all(len(words[i]) == 1 for i in ends)
    return tuple((i - 6, words[i][0], pages.get(i)) for i in ends)


def meeting(rows, axis):
    for i in range(6):
        stock = 1 + (i in (axis, axis + 3))
        for word in bytes.fromhex(rows.get(str(i), [""])[0]):
            stock += 1 if word % 8 >= 3 else -1
            assert stock >= 1
            if stock == 3:
                return True
    return False


def herald(pair):
    (i, _, p), (j, _, q) = pair
    return (j - i) % 6 in (1, 5) and p == (i, 2) and q == (j, 2)


def check(reverse, raw, earlier):
    bank = load(HERE / ("held.json.gz" if reverse else "books.json.gz"))
    sites = raw["sites"]
    chart = [raw["chart"][str(x)] for x in sites]
    outgoing = [[sites.index(v) if v in sites else None for v in doors] for doors, _ in chart]
    incoming = [[sites.index(v) if v in sites else None for v in
                 (peers[::-1] if reverse and i < 6 else peers)]
                for i, (_, peers) in enumerate(chart)]
    counts, by_axis = Counter(), Counter()
    signatures = defaultdict(Counter)
    assert bank.keys() == earlier.keys()
    for key, arms in bank.items():
        n, axis = map(int, key.split("/"))
        old_meeting, serial = earlier[key]
        for label, rows in arms.items():
            guard, order = label.split("/")
            guard = int(guard)
            pair = recover(rows, axis, guard, incoming, outgoing)
            actual = order == "joint" and meeting(rows, axis)
            # One grant has cleared before the next admission on the serial arms.
            if not reverse:
                plain = {i: bytes(b % 8 for b in bytes.fromhex(data[0])).hex()
                         for i, data in rows.items()}
                if order == "joint":
                    index = VERTEX["pairs"].index((axis, axis + 3))
                    assert plain == raw["pairs"][n][index]
                    assert actual == bool(old_meeting)
                else:
                    assert plain == serial[order == "ba"]
            report = herald(pair)
            counts[guard, "truth", actual] += 1
            counts[guard, "report", actual] += report
            counts[guard, "two inks", actual] += all(b // 8 == 3 for _, b, _ in pair)
            counts[guard, "same original", actual] += pair[0][2] is not None and pair[0][2] == pair[1][2]
            signatures[guard, axis, pair][actual] += 1
            if guard and report and actual:
                by_axis[axis] += 1
                i, j = (p[0] for p in pair)
                if {i, j} in ({0, 5}, {2, 3}):
                    counts[guard, "opposite whole", True] += 1
    for guard in ((4,) if reverse else (0, 4)):
        unique = sum(c[True] for (g, _, _), c in signatures.items() if g == guard and not c[False])
        print("reversed" if reverse else "original", "catcher label", guard,
              "actual/nonmeeting", counts[guard, "truth", True], counts[guard, "truth", False],
              "reports/false alarms", counts[guard, "report", True], counts[guard, "report", False],
              "both received both source labels", counts[guard, "two inks", True], counts[guard, "two inks", False],
              "uniquely identifiable meetings", unique, "same original", counts[guard, "same original", True])
        assert counts[guard, "truth", True] + counts[guard, "truth", False] == 6561
        assert counts[guard, "same original", True] == counts[guard, "same original", False] == 0
        if not reverse:
            assert unique == (99 if guard else 0)
            assert counts[guard, "truth", True] == 210 and counts[guard, "two inks", False] == 417
    print("True heralds by axis", dict(sorted(by_axis.items())),
          "opposite whole-unit signs", counts[4, "opposite whole", True])
    return counts, by_axis


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the notebook checks.")
    original = load(BASE["PAIRED"] / "books.json.gz")
    controls = load(HERE.parent / "controls.json.gz")
    counts, by_axis = check(False, original, controls)
    assert by_axis == {0: 16, 1: 14, 2: 16}
    assert counts[4, "report", False] == 0
    counts, by_axis = check(True, original, controls)
    assert by_axis == {0: 14, 1: 16, 2: 14} and counts[4, "report", False] == 0
    assert counts[4, "opposite whole", True] == 14
