"""All timings for four correction units, with the diagnostic pulse kept fixed."""

from collections import Counter, defaultdict
from functools import cache
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "check.py"))


# Coordinate only for placing grants in a replay. Half 0 is the next
# eligible visit by P's lane after the nominal correction point.
@cache
def visit(side, owner, h, s):
    u, v, m, n = s
    if h == owner:
        # The buyer and outer station issue into the near one.
        sent = min(n, 3)
        m += 1 + int(any((v + i) % 3 == 0 for i in range(sent)))
        return (u, (v + sent) % 3, m, n - sent), None
    sent = min(m, 3)
    doors = tuple((u + i) % 3 for i in range(sent))
    return ((u + sent) % 3, v, m - sent, n + int(side in doors)), int(0 in doors)


def grant(s, i, j):
    return s[0], s[1], s[2] + i, s[3] + j


def march(side, owner, s, start, stop):
    responses = []
    for t in range(start, stop):
        s, b = visit(side, owner, t % 2, s)
        if b is not None:
            responses.append(b)
    return s, tuple(responses)


@cache
def orbit(side, owner):
    first = march(side, owner, (0, 0, 0, 0), 0, 32)[0]
    states = tuple(march(side, owner, first, 0, 2 * i)[0] for i in range(8))
    assert first == march(side, owner, first, 0, 16)[0] and len(set(states)) == 8
    return states


def bound(side, owner, index, n):
    states = orbit(side, owner)
    start = -22
    first = states[(index + start // 2) % 8]
    wanted = states[(index + 4 + 2 * n) % 8]
    # Near station pays response 16 in half 31 (P) or 32 (H).
    cutoff = 31 + owner
    goal = march(side, owner, wanted, 0, cutoff)[0]
    # The reference is the actual on-time grant, through the next probe cut.
    exact = march(side, owner, grant(states[index], 4 - n, n), 0, cutoff)[0]
    assert exact == goal
    group = {(first, 4 - n, n)}
    for t in range(start, cutoff + 1):
        for s, a, b in group:
            end = march(side, owner, grant(s, a, b), t, cutoff)[0]
            if end != goal:
                _, r = march(side, owner, end, cutoff, cutoff + 90)
                _, ref = march(side, owner, goal, cutoff, cutoff + 90)
                if r != ref:
                    return t
                # Even if the first payment matches from another configuration,
                # require convergence before the next diagnostic grant.
                assert (
                    march(side, owner, end, cutoff, 128)[0]
                    == march(side, owner, goal, cutoff, 128)[0]
                )
        # Before the next visit release any subset of the outstanding units.
        group = {
            (visit(side, owner, t % 2, grant(s, i, j))[0], a - i, b - j)
            for s, a, b in group
            for i in range(a + 1)
            for j in range(b + 1)
        }
    return cutoff + 1


def census():
    counts = Counter()
    for side, owner, index, n in product((1, 2), range(2), range(8), range(4)):
        first = bound(side, owner, index, n)
        counts[owner, first] += 1
    return counts


def early(marks, left, right, role, start):
    # Only rounds 16 to 23 of both local signals and partner marks
    # through 85 are used. Indices in each direct marks array start at one.
    initial = (left[start + 15 : start + 23], right[start + 15 : start + 23])
    first = initial[0]

    def shift(a, k):
        return a[k:] + a[:k]

    def total(i):
        j = start + 16 + i
        assert j + 1 <= start + 85
        return marks[j + 1] - marks[j] - 1

    candidates = [shift(first, j) for j in range(8)]
    choices = [
        (x, y)
        for x, y in product(candidates, repeat=2)
        if all(total(j) == x[j] + y[j] for j in range(7))
    ]
    assert len(choices) in (1, 2)
    a, b = choices[0]
    if len(choices) == 2:
        j = next(i for i in range(5) if a[i + 2] + b[i] != b[i + 2] + a[i])
        if total(64 + j) != a[j + 2] + b[j]:
            a, b = b, a
        assert total(64 + j) == a[j + 2] + b[j]
    after = (shift(first, 2), initial[1])
    targets = (a, b) if role == 0 else (b, a)
    doses = []
    for have, want in zip(after, targets, strict=True):
        (n,) = (n for n in range(4) if shift(have, (4 + 2 * n) % 8) == want)
        doses.extend((4 - n, n))
    return doses


def information(lab, panel):
    """Compare words and all carried dates, both before action and after holds."""
    for u in (0, 1):
        door = lab["near"][u].index(lab["ids"][1 - u])
        at_cut = defaultdict(list)
        at_rest = defaultdict(list)
        for key, row in panel["rows"].items():
            if not key.endswith("0000"):
                continue
            tape = bytes.fromhex(row["words"][u])
            end = [j for j, b in enumerate(tape) if b == door][63] + 3
            if u == 0:
                while tape[end] >= 3:
                    end += 1
            pos = sum(v >= 3 for v in tape[:end])
            front = tuple(row["front"][u])
            at_cut[tape[:end], front[:pos]].append(key[:-4])
            at_rest[tape, front].append(key[:-4])
        groups = {tuple(sorted(x)) for x in at_cut.values()}
        assert groups == {tuple(sorted(x)) for x in at_rest.values()}
        if u == 0:
            assert groups == {
                ("X+", "Y-"),
                ("X-", "Y+"),
                ("Z++",),
                ("Z+-",),
                ("Z-+", "Z--"),
            }
        else:
            assert len(groups) == 8


def align():
    cases = C["load"]("local")
    panels = C["load"]("poles")
    recovered = 0
    for case, panel in zip(cases, panels, strict=True):
        side = case["side"]
        lab = next(
            x
            for x in C["load"]("arms" + str(case["level"]))
            if x["side"] == side and x["bias"] and not x["priority_reversed"]
        )
        assert panel["ids"] == lab["ids"]
        information(lab, panel)
        for name, row in case["rows"].items():
            funding = panel["rows"][name + "0000"]["stock"]
            for owner in range(2):
                dates, pair = C["buyer"](lab, row, owner, 448)
                if owner == 1 and name == "X+":
                    c, d = pair
                    first = [96 + i - 1 for i in range(16, 52, 5)]
                    now = [sum(d[k : k + 4]) - 1 for k in first]
                    later = [sum(c[k + 6 : k + 10]) - 1 for k in first]
                    assert now == later and sorted(now) == [0] * 4 + [1] * 4
                for j in range(4):
                    start = 96 * j
                    expected = early(
                        dates[: start + 86],
                        pair[0][: start + 23],
                        pair[1][: start + 23],
                        owner,
                        start,
                    )
                    assert (
                        expected == row["actions"][2 * j + 1][owner * 4 : owner * 4 + 4]
                    )
                    recovered += 1
                for i, word in enumerate(pair):
                    pos = 4 * owner + 2 * i
                    s = (0, 0, funding[pos + 2] - 1, funding[pos + 3] - 1)
                    states = orbit(side, owner)
                    for j in range(4):
                        s, _ = march(side, owner, s, 0, 128)
                        assert s in states
                        idx = states.index(s)
                        pulse = row["actions"][2 * j][pos : pos + 2]
                        assert pulse == ([1, 3] if i == 0 else [2, 2])
                        advanced = grant(s, *pulse)
                        u, bits = march(side, owner, advanced, 0, 42)
                        assert u == states[(idx + 21 + (2 if i == 0 else 0)) % 8]
                        assert (
                            bits[15 + owner : 20 + owner]
                            == word[j * 96 + 79 : j * 96 + 84]
                        )
                        s = march(side, owner, u, 42, 64)[0]
                        assert s in states
                        s = grant(s, *row["actions"][2 * j + 1][pos : pos + 2])
                        _, sequence = march(side, owner, s, 0, 124)
                        p = (j + 1) * 96 + 15
                        assert sequence[15 + owner : 60 + owner] == word[p : p + 45]
    assert recovered == 256
    print(recovered, "local decisions through contact 85")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    align()
    counts = census()
    assert all(min(t for (u, t) in counts if u == h) == 26 + h for h in (0, 1))
    print("first failed cuts", sorted(counts.items()))
