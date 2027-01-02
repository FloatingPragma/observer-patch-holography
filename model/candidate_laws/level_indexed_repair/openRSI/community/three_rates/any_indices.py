"""Check the two mixtures and probability bounds in ANY_INDICES.md."""

from fractions import Fraction as Q
from itertools import product

from pathlib import Path
from runpy import run_path

base = run_path(str(Path(__file__).with_name("corners.py")))
CORNERS, total = base["CORNERS"], base["total"]


def activation(p):
    """Mass per activation subset of cardinality j, j=0,...,3."""
    return tuple((2 * p) ** j * (1 - 2 * p) ** (3 - j) for j in range(4))


def check(rate, hmin, weights):
    w, b, g0, g1, g2, h = weights
    assert min(weights) >= 0
    d = sum(weights)
    assert Q(h, d) <= hmin
    assert Q(h + g0 + g1 + g2, d) <= Q(7, 16)
    laws = [activation(Q(22, 49))]
    laws += [tuple(Q(x, total(c)) for x in c) for c in CORNERS]
    laws += [activation(Q(1, 2))]
    for j, want in enumerate(activation(rate)):
        assert sum(n * v[j] for n, v in zip(weights, laws)) == d * want
    print(f"p = {rate}, weights sum to {d}, all activation masses verified.")


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    # The two remaining sign callers may exchange order between branches.
    choices = []
    for order in product((0, 1), repeat=2):
        counts = [sum(1 if i == first else 2 for first in order) for i in (0, 1)]
        assert max(counts) <= 4
        p, q = [Q(1, 2 ** (c - 1)) for c in counts]
        choices.append(1 - (1 - p) * (1 - q))
    assert min(choices) == Q(7, 16)
    check(Q(16, 35), Q(1, 8), [117649, 76650, 15386, 72240, 18200, 42875])
    check(Q(25, 54), Q(1, 4), [117649, 137360, 723, 72000, 11800, 113177])


if __name__ == "__main__":
    main()
