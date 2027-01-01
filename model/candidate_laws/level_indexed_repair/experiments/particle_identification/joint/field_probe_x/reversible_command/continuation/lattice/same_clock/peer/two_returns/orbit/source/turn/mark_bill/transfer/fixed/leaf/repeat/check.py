"""Compare repeated settings from P alone, then from P and H, and audit both bills."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "check.py"))
PAIR = run_path(str(HERE.parents[1] / "root/check.py"))
DIGEST = "1c9ec44dd7aa9d5d0d9a85909e11d37e2bd00abb905fc5501b4a708c1256e295"


def archive(folder, digest):
    raw = decompress((folder / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == digest
    labs = json.loads(raw)
    assert [lab["sites"][0] for lab in labs] == [662994, 1728332]
    return labs


def position(decode, b, marks, t):
    return decode[
        tuple((b[q - 1], int(marks[q] == marks[q - 1])) for q in range(t - 2, t + 1))
    ]


def read(decode, b, marks):
    before = position(decode, b, marks, 48)
    after = position(decode, b, marks, 68)
    r8 = 3 * (after - before - 1) % 8
    r3 = (marks[48] - marks[68]) % 3
    return (9 * r8 + 16 * r3) % 24


def earlier(lab, chart, decode):
    """All eight old openings. Recover the opening class and which setting was used."""
    seen = {}
    for key, run in lab["runs"].items():
        g, e, n = map(int, key)
        marks, _ = R["clock"](chart, lab["sites"], run)
        p, _, _, _, _, f, _ = lab["sites"]
        slot = 3 + chart[p][1].index(f)
        rows = bytes.fromhex(run["words"][str(p)]).split(bytes(range(3)))
        b = [int(slot in row) for row in rows[1:49]]
        a = position(decode, b, marks, 48)
        tag = (a, (marks[48] - marks[53]) % 3)
        assert tag == ((g - 2) % 8, e)
        seen.setdefault(n, set()).add(tag)
    assert len(lab["runs"]) == 48 and [len(seen[n]) for n in range(3)] == [16] * 3


def inspect(lab, old):
    assert lab["sites"] == old["sites"]
    p, _, _, _, _, f, y = lab["sites"]
    first = 1 if p == 662994 else 3
    chart = {int(u): row for u, row in lab["chart"].items()}
    assert all(
        lab["chart"][u] == row for u, row in old["chart"].items() if u in lab["chart"]
    )
    steady, step = R["WHEEL"]["cycle"](chart, p, f, y, 2)
    decode = PAIR["table"](R["WHEEL"]["wheel"](chart, p, f, y, 2))
    old_chart = {int(u): row for u, row in old["chart"].items()}
    earlier(old, old_chart, decode)
    assert set(lab["runs"]) == {
        f"{first + 2 * i}/{j}" for i in (0, 1) for j in range(3 if i else 25)
    }
    replay = R["VERIFY"]["replay"]
    controls = (((1, 0), (1, 1), (1, 1)), ((0, 1), (0, 0), (1, 0)))
    seen = {}
    transcripts = {}
    shared = {}
    answers = Counter()
    total = 0
    for key, run in lab["runs"].items():
        g, j = map(int, key.split("/"))
        count, facts, b = replay(lab, chart, key)
        total += count
        assert shared.setdefault(g, facts[48]) == facts[48]
        if j < 2:
            orig = f"{g}{j}1"
            _, prefix, old_bits = replay(old, old_chart, orig)
            assert facts["prefix"] == prefix["prefix"] and b == old_bits
            assert run["bills"]["68"] == old["runs"][orig]["bills"]["68"]
        marks, _ = R["clock"](chart, lab["sites"], run)
        # Verify that the three-bit reader has reached a steady segment again.
        state = (0, 0, 0, 0)
        for t in range(1, 69):
            if t in (46, 47, 48, 66, 67, 68):
                phase = position(decode, b, marks, 48 if t <= 48 else 68)
                assert state == steady[(phase + 2 * (t - (48 if t <= 48 else 68))) % 8]
            state, (paid, _, _) = step(state)
            assert int(paid) == b[t - 1]
            state = (
                state[0] + g * (t == 8) + (t == 49),
                state[1] + j * (t == 48),
                *state[2:],
            )
        assert read(decode, b, marks) == j % 24
        if j < 3:
            assert (b[48], b[54]) == controls[(g - first) // 2][j]
            assert b[44] == int(g == first)
            answers[j, b[48], b[54]] += 1
        if g == first:
            # A further comparison identified after the fixed two-answer test.
            assert b[50] == int(j != 0)
            assert b[48:68].index(0) + 49 == 51 + (j + 1) // 2
            transcripts[j] = tuple(b[48:68])
            seen[j] = (position(decode, b, marks, 68), marks[68], *R["bill"](run, 68))
    for j in range(17):
        a, m, u, v = seen[j]
        assert seen[j + 8] == (a, m + 1, u - 1, v - 1)
    assert len({v[:2] for v in seen.values()}) == 25
    assert len(set(transcripts.values())) == 13
    for j in range(1, 24, 2):
        assert transcripts[j] == transcripts[j + 1]
    print("P", p, "non-sink payments", total, "paired", answers)
    print(
        "Position, reported Y number and two bills",
        {j: seen[j] for j in (0, 1, 2, 8, 16, 24)},
    )
    return total


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    labs = archive(HERE, DIGEST)
    original = archive(HERE.parent, R["DIGEST"])
    print("Matched payments", sum(map(inspect, labs, original)))
