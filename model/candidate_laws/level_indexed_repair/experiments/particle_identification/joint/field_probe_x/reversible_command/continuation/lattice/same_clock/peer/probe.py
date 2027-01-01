"""Restoring probes read by W. Only interior peer marks enter decode()."""

from functools import cache
from pathlib import Path
from runpy import run_path

R = run_path(str(Path(__file__).resolve().parents[1] / "replay.py"))
CUTS = tuple(sorted(R["CUTS"]))
LABELS = tuple(R["reading"](s) for s in CUTS)
PROBE = "PNNWWPNNWP"
SHORT = "NZNWNP"


@cache
def grant(s, letter):
    """Follow one paid clearance. Encode W issues on door k as -1-k."""
    hand = list(s)
    sender = "NWPZ".index(letter)
    marks = []
    n = 0
    while sender >= 0:
        k = hand[sender]
        hand[sender] = (k + 1) % 3
        peer = k + 1 if sender == 0 else (0 if k == 0 else -1)
        if sender == 1:
            marks.append(-1 - k)
        if peer == 1:
            marks.append(n)
        if peer == 0:
            n += 1
        sender = peer
    t = tuple(hand)
    assert R["S"]["step"](s, letter)[0] == t
    return t, n, tuple(marks)


def read(s, word):
    t = s
    n = 0
    full = []
    for letter in word:
        t, r, part = grant(t, letter)
        full.extend(x + n if x >= 0 else x for x in part)
        n += r
    assert t == s and 2 * n == len(word)
    marks = tuple(x for x in full if x >= 0)
    return tuple(full), marks, tuple(x for x in marks if 0 < x < n)


@cache
def table():
    decoder = {read(s, PROBE)[2]: R["reading"](s) for s in CUTS}
    assert len(decoder) == 9
    return decoder


def decisions(marks):
    """Emit (reply, one-based receipt) on the first unambiguous delivered prefix."""
    origin, previous = 2 + 14, 2
    pending = ()
    for i, mark in enumerate(marks, 1):
        assert previous <= mark <= origin + 5
        previous = mark
        t = mark - origin
        if t <= 0:
            continue
        if t < 5:
            pending += (t,)
            alternatives = [
                v for k, v in table().items() if k[: len(pending)] == pending
            ]
        else:
            # This delivered mark closes the interior. Silence cannot close it.
            alternatives = [table()[pending]]
        assert alternatives
        if len(alternatives) == 1:
            yield alternatives[0], i
            origin += 19
            pending = ()


def decode(marks, intervals):
    """The number of trials is used only to check completeness after prediction."""
    replies = [pair for pair, _ in decisions(marks)]
    assert len(replies) == intervals
    return replies


def permutations(prefix, remaining):
    """All distinct strings with the prescribed grant counts."""
    if not any(remaining):
        yield prefix
    for i, n in enumerate(remaining):
        if n:
            rest = remaining[:i] + (n - 1,) + remaining[i + 1 :]
            yield from permutations(prefix + "NWPZ"[i], rest)


def candidates(size):
    """Necessary whole-turn counts. read() checks actual return on each start."""
    if size % 2:
        return
    for n in range(size + 1):
        turns, remainder = divmod(n + size // 2, 3)
        if remainder:
            continue
        for w in range(size - n + 1):
            for p in range(size - n - w + 1):
                counts = n, w, p, size - n - w - p
                if all((k + turns) % 3 == 0 for k in counts[1:]):
                    yield from permutations("", counts)


def compare(size):
    count = 0
    best = [0] * 4
    complete = [0] * 4
    for word in candidates(size):
        count += 1
        full, marks, interior = zip(*(read(s, word) for s in CUTS), strict=True)
        known = tuple((a, m) for (a, _), m in zip(LABELS, marks, strict=True))
        for index, keys in enumerate((full, marks, interior, known)):
            distinct = len(set(keys))
            best[index] = max(best[index], distinct)
            complete[index] += distinct == 9
    return count, tuple(best), tuple(complete)


def proof():
    assert len(set(LABELS)) == len(CUTS) == 9
    assert len({read(s, SHORT)[0] for s in CUTS}) == 9
    assert len(table()) == 9 and len({frozenset(key) for key in table()}) == 9
    assert table()[(1, 4)] == (1, 2) and table()[(2, 3)] == (1, 0)
    control = {R["reading"](s): read(s, "NNNNWWWPPP")[2] for s in CUTS}
    assert len(set(control.values())) == 5
    assert control[1, 2] == control[1, 0] == (1, 3)
    for s in CUTS:
        _, marks, interior = read(s, PROBE)
        actual = tuple(16 + x for x in marks)
        assert decode(actual, 1) == [R["reading"](s)]
        if interior in ((1, 2), (1, 3), (2, 3)):
            assert marks[-1] == 5 and not list(decisions(actual[:-1]))
    contrast = (R["BY_READING"][2, 0], R["BY_READING"][2, 2])
    assert {read(s, "NNPPNNNP")[1] for s in contrast} == {(0, 2, 4)}
    assert len({read(s, PROBE)[2] for s in contrast}) == 2
    assert not any(list(candidates(n)) for n in (1, 2, 3, 4, 5, 7, 9))
    results = {n: compare(n) for n in (6, 8, 10)}
    assert results == {
        6: (211, (9, 5, 5, 7), (3, 0, 0, 0)),
        8: (2688, (9, 8, 7, 8), (148, 0, 0, 0)),
        10: (34290, (9, 9, 9, 9), (5429, 8, 8, 19)),
    }
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(
        "Grant count: number of restoring words, best separation, complete readers",
        proof(),
    )
    print("Interior marks and replies", table())
