"""Exact conditional probabilities of whole signed records for four preparation pools."""

from collections import Counter
from fractions import Fraction
from pathlib import Path
from runpy import run_path
import sys

G = run_path(str(Path(__file__).resolve().parent / "read.py"))
B = G["B"]
CELLS = ("00", "01", "10", "11")
# Rows of the square. Coordinates use the weighted inner product below.
RAYS = ((1, -1, 0, 0), (0, 0, 1, -1), (1, 0, -1, 0), (0, 1, 0, -1))


def probabilities(xs):
    counts = Counter(xs)
    return Counter({k: Fraction(n, counts.total()) for k, n in counts.items()})


def fit(panel, answers, times, rev):
    trials = {h: G["run"](h, times, rev)[B] for h in panel}
    rows = {
        i: [trials[h] for h in panel if answers[h] == c] for i, c in enumerate(CELLS)
    }
    for index, v in enumerate(RAYS):
        axis, value = divmod(index, 2)
        # In the three-dimensional subspace sum(v)=0, the coordinate
        # effects have quadratic forms len(rows[i]) * |v_i|^2.
        assert sum(v) == 0
        weight = [len(rows[i]) * x * x for i, x in enumerate(v)]
        norm = sum(weight)
        prediction = Counter()
        for i, w in enumerate(weight):
            for word, q in probabilities(rows[i]).items():
                prediction[word] += Fraction(w, norm) * q
        recorded = probabilities(
            trials[h] for h in panel if int(answers[h][axis]) == value
        )
        assert prediction == recorded and prediction.total() == 1


def check():
    eleven = G["experiment"]()
    G["check_new"](eleven)
    for rev in (False, True):
        answers = {h: G["decode"](G["run"](h, G["JOINT"], rev)[B]) for h in eleven}
        for pool, counts in [(G["FOUR"], [1, 1, 1, 1]), (eleven, [2, 1, 4, 4])]:
            assert [sum(answers[h] == s for h in pool) for s in CELLS] == counts
            a, b, c, d = counts
            p = Fraction(b, a + b), Fraction(d, c + d)
            assert sum(p) == (1 if len(pool) == 4 else Fraction(5, 6))
            print("Release count", len(pool), "L=1 on E pools", *(str(x) for x in p))
            for t in [(i,) for i in range(1, 13)] + [(1, 1), G["JOINT"]]:
                fit(pool, answers, t, rev)
    print("All full-book frequencies reproduced on both panels and priorities")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Run python3 -IBS dimensions.py")
    check()
