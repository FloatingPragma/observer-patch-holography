"""Two restored directions for PC-91359. Run with python3 -IBS planes_pair.py."""

from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

base = run_path(str(Path(__file__).with_name("planes_chords.py")))
dot = base["dot"]
transform = base["transform"]
chords = base["chords"]
brackets = base["brackets"]
u = base["X"]
v = (F(1599, 1601), F(80, 1601))
kept = base["ALICE"]

# Numerators of the two chord masses over 10^8.
alpha = [9101602, 9973209, 29784022, 29793412, 9984366, 8927595, 2177350]
beta = [23941, 28383, 84605, 75215, 17225, 14415, 14660]


def main():
    full = [u, v] + kept
    assert all(dot(a, a) == 1 for a in full)
    assert base["C"] ** 2 + base["S"] ** 2 == 1
    for i in range(len(full)):
        after = full[:i] + full[i + 1 :]
        assert sum(brackets(q)[0] for q in chords(after)) > 1
    d = [transform(q) for q in chords(kept)]
    p = tuple((x + y) / 2 for x, y in zip(transform(u), transform(v)))
    q = tuple((x - y) / 2 for x, y in zip(transform(u), transform(v)))
    a = [F(x, 10**8) for x in alpha]
    b = [F(x, 10**8) for x in beta]
    assert len(a) == len(b) == len(d)
    assert sum(a) + sum(b) == 1
    for x, y, chord in zip(a, b, d):
        assert x >= abs(dot(p, chord)) and y >= abs(dot(q, chord))
        assert (x + y) ** 2 >= dot(chord, chord)
    checks = 0
    for signs in product((-1, 0, 1), repeat=len(d)):
        w = tuple(sum(s * e[j] for s, e in zip(signs, d)) for j in (0, 1))
        for h, opposite in ((p, b), (q, a)):
            cap = sum(x for x, s in zip(opposite, signs) if s == 0)
            bound = 1 + dot(h, w) - cap
            total = (h[0] + w[0], h[1] + w[1])
            assert bound >= 0 and bound**2 >= dot(total, total)
            checks += 1
    print(f"PC-91359 verified {checks} bounds for all Bob directions.")


if __name__ == "__main__":
    main()
