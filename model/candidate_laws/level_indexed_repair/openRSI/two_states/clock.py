"""Compare an autonomous first-tick optimum with observer 19's next answers."""

from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
read = run_path(str(HERE.parent / "clock/threshold/read.py"))
f = read["F"]


def books():
    words = Counter()
    for rows in (f["T"]["records"](), f["C"]["records"](), f["U"]["records"](f["T"])):
        for row in rows:
            dates = read["ticks"](row)
            assert all(b - a in (1, 2) for a, b in zip(dates, dates[1:]))
            w = "".join(str(int(b - a == 1)) for a, b in zip(dates, dates[1:]))
            assert len(w) == 100 and w.index("1") + 1 == 20 + 2 * row[1]
            words[w] += 1
    assert len(words) == 14 and words.total() == 704
    return words


def probability(w, p, t):
    h, low = Q(1), Q(0)
    for label in w:
        if label == "0":
            h, low = (1 - p) * low, h
        else:
            h, low = p * t * low, p * (1 - t) * low
    return h + low


def check():
    parity = Counter()
    paired = Counter()
    for w, n in books().items():
        i, j, k, d, e = [m for m, c in enumerate(w, 1) if c == "1"]
        assert (j, k) == (i + 1, i + 19) and d % 2 == 1 and i % 2 == 0
        assert 20 <= i <= 42 and e <= 81
        parity[e % 2] += n
        if i in (26, 42):
            paired[i, d, e] += n
        p = Q(2, i)
        q = 1 - p
        for t in (Q(0), Q(1, 3), Q(1, 2), Q(2, 3), Q(3, 4), Q(1)):
            first = p * q ** (i // 2 - 1)
            assert probability(w[:i], p, t) == first
            assert probability(w[:j], p, t) == first * p * (1 - t)
            assert probability(w[:k], p, t) == first * p**2 * q**8 * t * (1 - t)
            assert probability(w[:d], p, t) == first * p**3 * q ** (
                8 + (d - k - 2) // 2
            ) * t**2 * (1 - t)
            last = (
                q * t**2 * (1 - t) ** 2 if e % 2 == 0 else t**3 * (1 - t) * (q + p * t)
            )
            assert probability(w, p, t) == p**5 * q**45 * last

        # The odd case has one critical point between 3/4 and 1.
        def derivative_factor(v):
            return 3 * q + 4 * (p - q) * v - 5 * p * v * v

        assert derivative_factor(Q(3, 4)) > 0 > derivative_factor(1)
    assert parity == {0: 128, 1: 576}
    assert paired == {
        (26, 49, 61): 64,
        (26, 55, 62): 64,
        (42, 65, 77): 64,
        (42, 71, 78): 64,
    }
    print("First, fourth and fifth ticks", dict(sorted(paired.items())))
    print("Fifth tick at even or odd index", parity[0], parity[1])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
