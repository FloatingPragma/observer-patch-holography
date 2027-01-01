"""Check the local turn independently of its native controller."""

from itertools import combinations_with_replacement
from pathlib import Path
from runpy import run_path

C = run_path(str(Path(__file__).with_name("check.py")))
load, buyer, readout = C["load"], C["buyer"], C["readout"]


def add(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def shift(a, k):
    return a[k:] + a[:k]


def exercise(template):
    # Identify the unordered pair from the prior seven sums, then order it.
    w = [shift(template, k) for k in range(8)]
    pairs = list(combinations_with_replacement(w, 2))
    assert [len({add(a, b)[:n] for a, b in pairs}) for n in (6, 7)] == [28, 36]
    diffs = [tuple(v - u for u, v in zip(x, shift(x, 2), strict=True)) for x in w]
    assert [len({d[:n] for d in diffs}) for n in range(1, 6)] == [3, 4, 6, 7, 8]
    for a, b in pairs:
        if a != b:
            assert add(shift(a, 2), b)[:5] != add(a, shift(b, 2))[:5]


def part(lab, row):
    # A and B at P, C and D at H. Check that each carried credit is
    # exactly the credit just before the other buyer paid this contact.
    buyers = [buyer(lab, row, i, 448) for i in (0, 1)]
    for u, (marks, own) in enumerate(buyers):
        v = 1 - u
        j = 0
        count = 0
        first = lab["near"][v].index(lab["ids"][u])
        for symbol in bytes.fromhex(row["words"][v]):
            if symbol == first:
                j += 1
                assert marks[j] == count
            count += int(symbol >= 3)
        assert j == len(marks) - 1
        a, b = buyers[v][1]
        assert tuple(marks[j + 1] - marks[j] - 1 for j in range(1, 449)) == add(a, b)
    return buyers[0][1] + buyers[1][1]


def check_run(lab, entry):
    C["replay"](lab, entry, "", 0)
    streams = part(lab, entry)
    moves = entry["actions"]
    assert len(moves) == 8
    for k in range(4):
        start = 96 * k
        before = [x[start + 15 : start + 23] for x in streams]
        after = [x[start + 79 : start + 87] for x in streams]
        advance = streams[0][start + 15 : start + 23]
        assert len(set(shift(advance, j) for j in range(8))) == 8
        # Check both the diagnostic move and all four separate, predicted prices.
        assert moves[2 * k] == [1, 3, 2, 2] * 2
        for i, nxt in enumerate((2, 3, 1, 0)):
            assert after[i] == shift(before[i], 2 if i % 2 == 0 else 0)
            m, n = moves[2 * k + 1][2 * i : 2 * i + 2]
            assert (
                m + n == 4
                and 0 <= n < 4
                and shift(after[i], (m + 3 * n) % 8) == before[nxt]
            )
            # Keep the whole payment signal through the late comparison block.
            assert (
                streams[i][start + 111 : start + 154]
                == streams[nxt][start + 15 : start + 58]
            )
        x = readout(streams, start)
        y = readout(streams, start + 96)
        assert all(a[1:] + a[:1] == b for a, b in zip(x, y, strict=True))
    assert readout(streams, 0) == readout(streams, 384)


def witness(lab, old, new):
    x, y = "Z--", "Z-+"

    def record(row):
        return row["words"][0], row["front"][0]

    def prefix(row, n):
        paid = 3 + lab["priority"][0].index(lab["ids"][1])
        tape = bytes.fromhex(row["words"][0])
        end = [j for j, b in enumerate(tape) if b == paid][n - 1] + 1
        return tape[:end], row["front"][0][: sum(b >= 3 for b in tape[:end])]

    assert record(old[x + "0000"]) == record(old[y + "0000"])
    for archive, key in ((old, "1111"), (new, "")):
        r, s = (archive[z + key] for z in (x, y))
        assert prefix(r, 64) == prefix(s, 64)
        assert prefix(r, 65)[0] == prefix(s, 65)[0]
        assert prefix(r, 65)[1][:-1] == prefix(s, 65)[1][:-1]
        a, b = (prefix(h, 65)[1][-1] for h in (r, s))
        if not key:
            assert (a, b) == (117, 116)
        else:
            assert a != b


def main():
    panels = {(r["level"], r["side"]): r["rows"] for r in load("poles")}
    labs = {
        (r["level"], r["side"]): r
        for level in (2, 202)
        for r in load("arms" + str(level))
        if r["bias"] and not r["priority_reversed"]
    }
    count = 0
    for w in ("10100100", "10010100"):
        exercise(tuple(map(int, w)))
    for case in load("local"):
        key = case["level"], case["side"]
        lab = labs.pop(key)
        new = case["rows"]
        old = panels[key]
        assert len(new) == 8
        for name, row in new.items():
            check_run(lab, dict(stock=old[name + "0000"]["stock"], **row))
            count += 32
        witness(lab, old, new)
        print(key, "256 matched rotations and paid comparison", flush=True)
    assert not labs and count == 1024


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
