"""Transfer the fixed gap dictionary to the sibling test's four feeder lengths."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "check.py"))
F = run_path(str(HERE.parent / "future.py"))
X, A, Y = C["X"], C["A"], C["Y"]


def audit(row, d, slots, marks):
    """Independent checks after the predictions, including the hidden X book."""
    depth = row["depth"]
    tapes = [bytes.fromhex(w) for w in row["words"]]
    assert F["separated"](tapes, d, slots) == (depth > 1)
    crossed = []
    budget = [s - 1 for s in row["stock"]]
    assert budget == [0] * (11 + depth) + [(9000, 24000, 63000, 160000)[depth - 1]]
    C["R"]["settle"](row, (d, slots), budget, row["first"], 0, tapes, A, crossed)
    assert sum(bool(x) for x in crossed) == (
        0 if depth > 1 else (319 if row["level"] == 2 else 352)
    )
    if depth > 1:
        # Each return closes a single trip, identified at both ends.
        trips = []
        n = 0
        for t in tapes[X]:
            if t == slots[X][A]:
                n += 1
            if t < 3 and d[X][t] == A:
                trips.append(n)
        assert len(trips) == len(set(trips))
        assert trips == [m // 3 for _, m in marks]


def read(row, lookup):
    d, slots = C["R"]["contacts"](row, A)
    counts = [0, 0]
    marks = []
    for t in bytes.fromhex(row["words"][A]):
        if t < 3:
            if d[A][t] == X:
                counts[1] += 3
        else:
            counts[0] += 1
            if t == slots[A][X]:
                marks.append(tuple(counts))
    tape = bytes.fromhex(row["words"][Y])
    at = [j for j, v in enumerate(tape) if v == slots[Y][X]]
    assert row["first"][X] == 0 and d[X] == (
        [2, A, Y] if row["level"] == 2 else [2, Y, A]
    )
    score = [Counter(), Counter()]
    wrong = Counter()
    for number in range(53, 266):
        coords = marks[number - 53 : number]
        assert len(coords) == 53
        j = number - 1 + int(row["level"] == 202)
        assert j + 1 < len(at) and at[j + 1] + 432 <= len(tape)
        for index, dates in enumerate(zip(*coords, strict=True)):
            key = bytes(b - a for a, b in zip(dates, dates[1:]))
            if key not in lookup:
                score[index]["absent"] += 1
                continue
            words = bytearray()
            for p in lookup[key][1]:
                words.extend((slots[Y][p // 3], p % 3))
            ok, shifted = (tape[k : k + 432] == words for k in at[j : j + 2])
            score[index][ok, shifted] += 1
            if not ok:
                heard = tape[at[j] : at[j] + 432]
                first = next(i for i, v in enumerate(heard) if v != words[i])
                if not wrong:
                    assert (number, j + 1, first, words[1], heard[1]) == (
                        61,
                        62,
                        1,
                        0,
                        1,
                    )
                wrong[first] += 1
    depth = row["depth"]
    lost = (
        213
        if depth <= 2
        else (104 if (depth, row["level"], row["priority"]) == (3, 202, True) else 0)
    )
    assert score[0] == Counter({"absent": lost, (True, False): 213 - lost})
    if depth > 1:
        assert score[1] == {(True, False): 213}
    elif row["level"] == 2:
        assert score[1] == {"absent": 213}
    else:
        assert score[1] == {"absent": 163, (False, False): 50}
        assert wrong == {1: 26, 2: 4, 4: 8, 6: 4, 8: 4, 10: 4}
    audit(row, d, slots, marks)
    return score


def main():
    records = C["P"]["M"]["rows"]("busy.json.gz")
    assert sorted((r["level"], r["depth"], r["priority"]) for r in records) == [
        (level, depth, rev)
        for level in (2, 202)
        for depth in range(1, 5)
        for rev in (False, True)
    ]
    for level in (2, 202):
        base = next(
            r for r in C["P"]["M"]["rows"]("moved.json.gz") if r["level"] == level
        )
        d, _ = C["R"]["contacts"](base, A)
        tree = [[v if v < 12 else -1 for v in row] for row in d[:12]]
        lookup, _, _ = C["build"](tree)
        for r in records:
            if r["level"] == level:
                actual, _ = C["R"]["contacts"](r, A)
                assert [[v if v < 12 else -1 for v in a] for a in actual[:12]] == tree
                print(level, r["depth"], r["priority"], read(r, lookup), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
