"""Who can change the late report at W? Only signed contacts and admission counts."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE.parents[4] / "openRSI/phase_marks/seven.py"))
C = run_path(str(HERE.parent / "control.py"))
W = 35
DIGEST = "08d1a5696a10b1d2748ee523d11911e278d3b4ad97a447505a419de6d664ee20"


def archive():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    table, rows = json.loads(raw)
    data = {}
    for flip, j, a, b, cuts, prep, release in rows:
        key = flip, j, a, b
        assert key not in data
        setup = [bytes.fromhex(table[k]) for k in prep]
        words = [bytes.fromhex(table[k]) for k in release]
        mark = cuts[0][W]
        assert mark == 49 + j
        flags = S["company"](words[W][mark:], 90 - (25 + j // 2))
        data[key] = setup, words, cuts, flags
    return data


def crossings():
    raw = decompress((HERE / "cross.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "489dd94b47fa98fafa1b84fb2117991c75a465987b780a52628b39f5af46d7cb"
    )
    out = {}
    for flip, t, a, b, (before, cuts, pages) in json.loads(raw):
        key = flip, 2 * (t - 25), a, b
        assert key not in out
        words = list(map(bytes.fromhex, pages))
        out[key] = (
            list(map(bytes.fromhex, before)),
            words,
            cuts,
            S["company"](words[W][cuts[0][W] :], 90 - t),
        )
    assert set(out) == {
        (f, j, a, b)
        for f in (0, 1)
        for j in (28, 30)
        for a, b in ((0, 1), (1, 0), (1, 1))
    }
    return out


def before_89(hands, lane, doors, slots, j, a, b):
    """Compute only up through the service paying receipt 88."""
    tape = [bytearray() for _ in range(38)]
    purse = [96, 96] + [0] * 36
    hand = hands.copy()
    marks = [None] * 3
    received = 0
    issues = [0, 0]
    while received < 88:
        incoming = [[] for _ in range(38)]
        for u in range(lane, 38, 2):
            for _ in range(min(purse[u], 3)):
                v = doors[u][hand[u]]
                tape[u].append(248 + hand[u])
                hand[u] = (hand[u] + 1) % 3
                purse[u] -= 1
                if u < 2:
                    issues[u] += 1
                if v < 38:
                    incoming[v].append(slots[v].index(u))
        for v, payments in enumerate(incoming):
            if payments:
                tape[v].extend(251 + d for d in sorted(payments))
                purse[v] += len(payments)
        received += len(incoming[W])
        if marks[0] is None and len(tape[W]) >= 49 + j:
            assert len(tape[W]) == 49 + j
            marks[0] = list(map(len, tape))
            purse[W] += 3
        for u, amount in enumerate((a, b)):
            if marks[1 + u] is None and issues[u] >= 300:
                assert issues[u] == 300
                marks[1 + u] = list(map(len, tape))
                purse[u] += amount
        lane = 1 - lane
    assert received == 88 and lane == 1
    return tape, marks, purse, hand


def closing(word, k):
    """Return the length through the issue closing receipt number k."""
    seen = 0
    for i, op in enumerate(word, 1):
        if op >= 251:
            seen += 1
        elif seen >= k:
            return i
    raise AssertionError("No closing issue")


def validate(data, flips):
    past = run_path(str(HERE.parent / "early/past.py"))
    older = past["books"]()
    p = run_path(str(HERE / "predict.py"))
    base = C["BASE"]
    doors, order, hand, _ = base["opening"]()
    checked = Counter()
    for flip in flips:
        slots = [r[::-1] for r in order] if flip else order
        h, runs, _ = base["run"](doors, slots, hand, (25, 3))
        lane = runs[-1][0]
        setup = [bytes.fromhex(w) for w in C["R"]["pages"](runs)]
        for (f, j, a, b), (prep, words, cuts, bits) in data.items():
            if f != flip:
                continue
            assert prep == setup
            tape, marks, purse, head = before_89(h, lane, doors, slots, j, a, b)
            assert marks == cuts
            assert all(w.startswith(z) for w, z in zip(words, tape, strict=True))
            k = 25 + j // 2
            after = closing(words[W], k + 5)
            assert after <= cuts[1][W]
            # Use local matches, without synchronized taps at the two donors.
            assert p["path"](f, words, after, p["forecast"](f, words)) < 300
            assert p["forecast"](f, words) == bits[-2] == int(a == 0)
            assert bits[-2:] == (int(a == 0),) * 2
            if j % 2 == 0 and a == b and a in (0, 6):
                assert words == older[f, 3, k, 96 + a]
                checked["initial"] += 1
            if (f, j, 0, 0) in data:
                _, control, other, base_flags = data[f, j, 0, 0]
                assert cuts == other
                assert all(
                    x[:n] == y[:n]
                    for x, y, n in zip(words, control, cuts[1], strict=True)
                )
                assert base_flags[:-2] == bits[:-2]
            checked["cases"] += 1
        for j in range(25):
            for a in (0, 1):
                for b in (0, 1):
                    assert data[flip, j, a, b][3][-2] == 1 - a
            checked["four-way"] += 1
    assert checked == {"initial": 72, "cases": 306, "four-way": 50}
    print("Same as initial funding, total, four-way comparisons", dict(checked))


def targets(j):
    return (
        j,
        *(j + 2 * d - j % 2 for d in range(1, 6)),
        *(j + 2 * d - 1 + j % 2 for d in (1, 2)),
    )


def profile(data, f, j, extra):
    answers = []
    for i, target in enumerate(targets(j)):
        _, pages, cuts, _ = data[f, target, extra, extra]
        word = pages[W][cuts[0][W] :]
        bits = S["company"](word, 58 if i == 0 else 5)
        if not i:
            answers.extend(bits[:5] + bits[52:58])
        elif i < 6:
            answers.append(bits[1])
        else:
            answers.extend(bits[:5])
    assert len(answers) == 26
    return tuple(answers)


def restore(data):
    for f in (False, True):
        original, restored = [], []
        for j in range(25):
            extra, residue = 6 * (j // 12), j % 12
            original.append(profile(data, f, j, 0))
            restored.append(profile(data, f, j, extra))
            assert restored[-1] == original[residue]
            for i, k in zip(targets(j), targets(residue), strict=True):
                _, words, marks, _ = data[f, i, extra, extra]
                _, base, cuts, _ = data[f, k, 0, 0]
                assert all(
                    x[n:] == y[m:]
                    for x, n, y, m in zip(words, marks[0], base, cuts[0], strict=True)
                )
        assert len(set(original)) == 25 and len(set(restored)) == 12
        print(
            "Reversed",
            f,
            "fixed and restored classes",
            len(set(original)),
            len(set(restored)),
        )


if __name__ == "__main__":
    cases = archive()
    assert len(cases) == 294
    extra = crossings()
    assert not cases.keys() & extra.keys()
    restore(cases)
    validate(cases | extra, (False, True))
