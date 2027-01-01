"""Can 170 count the translated 106--77 exchanges using local operations?"""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
REMOTE = run_path(str(HERE / "compare.py"))
C = run_path(str(HERE.parent / "challenge.py"))
CASES = ("A/0-12-50", "A/0-44-50", "A/0-50-71", "A/44-50-71")


def local(word):
    # Credits 17 and onward are the new receipts at 170.
    received = [i for i, (inc, _) in enumerate(word) if inc]
    pulses = [i for i, t in enumerate(word) if t == (1, 135)]
    x, y, z = (pulses[i - 1] for i in (2, 3, 8))
    j = received[15]
    assert y < j < z and j == 30
    assert word[j - 1] == (0, 131)
    left = word[j - 2] != (1, 215)
    right = word[j] != (1, 135)
    short = not (left or right)
    # In quarter-ticks the best uniform additive error is one.
    assert abs(1 + 2 * (left + right) - 4 * int(not short)) == 1
    assert all(
        sum(1 - inc for inc, _ in word[i + 1 : end + 1]) == n
        for i, end, n in [(x, y, 3), (y, z, 12)]
    )
    return short, (x, y, z)


def rectangle(rows):
    words = [rows[k][0] for k in CASES]

    # At each position every current and immediately previous event and
    # every prefix count are available, even for the signed incoming doors.
    def context(word, j):
        return tuple(sorted(Counter(word[:j]).items())), word[j - 1], word[j]

    assert len({tuple(w[:11]) for w in words}) == 1
    for j in range(11, 35):
        a, b, c, d = (context(w, j) for w in words)
        assert Counter((a, c)) == Counter((b, d))
    assert {m for _, m, _ in rows.values()} == {(4, 10, 34)}
    assert [rows[k][2] for k in CASES] == [13, 13, 13, 12]
    # One additional bit resolves the two most recent symbols' ambiguity.
    assert words[2][:30] != words[3][:30]
    assert context(words[2], 30) == context(words[3], 30)
    assert [w[28:31] for w in words] == [
        ((1, 215), (0, 131), (1, 131)),
        ((0, 135), (0, 131), (1, 131)),
        ((0, 135), (0, 131), (1, 135)),
        ((1, 215), (0, 131), (1, 135)),
    ]


def check(size):
    rows = {}
    results = Counter()
    trials = C["trials"](size) if size >= 6 else C["T"]["trials"](size)
    for key, w, r, pair in trials:
        assert r["start"]["170"][0] == 16
        short, marks = local(w[170])
        if size >= 6:
            assert short == (pair["170"][32 - 17] == 39)
        if key in CASES or size >= 6:
            for cuts in REMOTE["frontiers"](w):
                counts = [sum(REMOTE["count"](w, r, cut)[0]) for cut in cuts]
                assert counts == [3, 6, 18 if short else 19]
            if key in CASES:
                rows[key] = (w[170], marks, counts[2] - counts[1])
        target = {44, 50, 71} <= set(map(int, key[2:].split("-")))
        assert short == target, key
        results[short] += 1
    if size == 3:
        rectangle(rows)
    assert (sum(results.values()), results[True]) == REMOTE["EXPECTED"][size]
    print(size, sum(results.values()), results[True], flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for n in (6, 7, 3, 4, 5, 2):
        check(n)
