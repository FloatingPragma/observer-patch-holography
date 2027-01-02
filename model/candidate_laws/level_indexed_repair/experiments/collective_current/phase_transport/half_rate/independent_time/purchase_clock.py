"""A single passive purchase detector on a possible quarter-period clock."""

from collections import Counter
from cmath import exp
from itertools import combinations, product
from math import cos, pi, sin, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "between_jobs.py"))
J = run_path(str(HERE / "job_ladder.py"))
GRID = tuple(j / 2 for j in range(16))
RINGS = (
    (range(0, 16, 4), "2010"),
    (range(2, 16, 4), "2010"),
    (range(1, 16, 2), "20201010"),
)


def previous():
    states, yes = J["operator"]()
    v = states[1, "1100"]
    for k in range(257):
        t = k / 512
        c, s = cos(pi * t), sin(pi * t)
        for spec, term, sign in (
            (J["LADDER"], c**3 + s**3, 1),
            (J["ALIAS"], (c + s) * (1 - c * s - 4 * c * c * s * s), -1),
        ):
            p = J["observe"](J["evolve"](v, spec, t), yes)
            assert abs(p - (1 + term) / 2) < 1e-12
            assert p >= (2 + sign * sqrt(2)) / 4 - 1e-12


def dimension(quiet=2):
    # Difference after a common translation proves orthogonality.
    words = {"A": RINGS[2][1], "B": RINGS[0][1] * 2}

    def separate(left, right):
        a, i = left
        b, j = right
        return any(
            words[a][i + t] != words[b][j + t] for t in range(-min(i, j), 8 - max(i, j))
        )

    spaces = [("A", i) for i in range(8)] + [("B", i) for i in range(4)]
    assert all(separate(left, r) for left, r in combinations(spaces, 2))
    assert all(separate(("B", 4), s) for s in spaces if s != ("B", 0))
    return sum(quiet if a == "B" else 1 for a, i in spaces)


def detector():
    projectors = {d: [] for d in "012"}
    initial = {}
    for group, (levels, word) in enumerate(RINGS):
        for r, d in enumerate(word):
            v = tuple(
                exp(-2j * pi * r * levels.index(j) / len(levels)) / sqrt(len(levels))
                if j in levels
                else 0j
                for j in range(len(GRID))
            )
            projectors[d].append(v)
            k = int(group > 0), (word * 3)[r : r + 8]
            assert k not in initial and abs(J["mean"](v, GRID) - 3 - k[0]) < 1e-12
            initial[k] = v
    assert len(initial) == 16
    for (i, v), (j, w) in product(initial.items(), repeat=2):
        assert abs(J["overlap"](v, w) - int(i == j)) < 1e-12
    for (_, prefix), v in initial.items():
        for i, d in enumerate(prefix * 2):
            actual = J["evolve"](v, GRID, i / 4)
            for k, proj in projectors.items():
                assert abs(J["observe"](actual, proj) - int(k == d)) < 1e-12
    return initial


def check():
    previous()
    assert dimension() == 16
    initial = detector()
    answers, held, matched = B["check"]()

    def result(k, z):
        if (k[-1], z[:8]) not in initial:
            return "outside"
        return "hit" if z[8:] == z[:8] else "miss"

    assert all(result(k, z) == "hit" for k, z in matched.items())
    stats = Counter(result(k, z) for k, z in held.items())
    assert stats == {"hit": 58, "miss": 1, "outside": 1}
    for k, z in answers.items():
        lev, rev, pr, c, d, o = k
        if d != "base":
            continue
        assert (o, z[:8]) in initial
        if lev == 5 and o and c != 3:
            assert z[:4] != z[8:12]
        else:
            assert z[:4] == z[8:12]
    print(len(matched), "compatible quarter schedules. Held continuations", stats)
    return answers, held, matched


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions.")
    check()
