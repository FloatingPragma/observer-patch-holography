"""Minimal consecutive history for additive local counts at 170."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
PRICES = {
    "ABcbCaABcbCaABc": 3,
    "ABcbCaBcACbaABc": 3,
    "AaAcBCbaABcbCaA": 3,
    "AaAcBCbaAcBCbaA": 2,
    "AaAcBCbaBcACbaB": 3,
    "BCbaAcBCbaABcbB": 2,
}
CASES = (
    "A/0-12-71",
    "A/44-50-71",
    ("load106", "A", "0-14-27-29-31-46-50-71"),
    ("load77", "A", "0-14-29-31-44-46-50-71"),
)
SIZES = (198, 660, 1485, 321, 24, 24, 96, 96)


def letters(word):
    return "".join(
        ("ABC" if inc else "abc")[(131, 135, 215).index(peer)] for inc, peer in word
    )


def intervals(text):
    dates = []
    value = 0
    for j, x in enumerate(text, 1):
        value += PRICES.get(text[max(0, j - 15) : j], 1)
        if x == "B":
            dates.append((j, value))
            if len(dates) == 8:
                break
    (i, a), (j, b), (k, c) = [dates[p - 1] for p in (2, 3, 8)]
    return (i, j, k), (b - a, c - b)


def check_rectangle(cases):
    words = [cases[key][0] for key in CASES]
    assert [cases[key][1] for key in CASES] == [26, 24, 24, 24]
    assert all(len(w) == 35 and w[:11] == words[0][:11] for w in words)
    assert [i + 1 for i, z in enumerate(zip(*words)) if len(set(z)) > 1] == [
        15,
        16,
        17,
        31,
        32,
        33,
    ]
    assert all(Counter(w[:17]) == Counter(words[0][:17]) for w in words)
    # At the end of each step, keep the current letter, thirteen older
    # letters and all six totals before that step.
    for j in range(11, 35):
        a, b, c, d = [(w[max(0, j - 13) : j + 1], Counter(w[:j])) for w in words]
        assert (a == b and c == d) or (a == d and b == c)
    print("The four input pairs agree at every position for windows through width 14.")


def books(size):
    if size < 6:
        return R["T"]["trials"](size)
    if size < 8:
        return R["PATHS"]["C"]["trials"](size)
    return R["trials"](size)


def main():
    assert all(len(x) == 15 and v > 0 for x, v in PRICES.items())
    cases = {}
    seen = {}
    total = Counter()
    for size, n in enumerate(SIZES, 2):
        counts = Counter()
        for key, w, r, _ in books(size):
            text = letters(w[170])
            (i, j, k), pair = intervals(text)
            assert (i, j) == (5, 11) and k in (35, 36)
            a, b = R["PATHS"]["lengths"](w)
            assert a == b == (*pair, sum(pair))
            first, later = pair
            assert first == 6 and later in (24, 26)
            assert seen.setdefault((text[i:j], text[j:k]), later) == later
            if key in CASES:
                cases[key] = text[:k], later
            counts[later] += 1
        assert sum(counts.values()) == n
        total.update(counts)
        print(size, n, counts[24], counts[26], flush=True)
    assert total == {24: 192, 26: 2712} and len(seen) == 10
    check_rectangle(cases)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
