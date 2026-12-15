"""Directed first colour transfers on a pair of alternating determinants."""

from fractions import Fraction
from itertools import product
import json
from pathlib import Path

import numpy as np

from ..row_26 import six_radii

OUT = Path(__file__).with_suffix(".json")
TRIANGLE = ("01", "12", "20", "10", "21", "02")
RECTANGLE = ("02", "13", "30", "21", "20", "31", "03", "12")
D = np.array([[1, 0, -1], [-1, 1, 0], [0, -1, 1]])


def odd(x, i, j):
    return (x - x.swapaxes(i, j)) / 2


def inputs():
    """Real dyadic column amplitudes. Normalize only when evaluating a probability."""
    e = np.zeros((3, 3, 3))
    for a in range(3):
        b, c = (a + 1) % 3, (a + 2) % 3
        e[a, b, c], e[a, c, b] = 1, -1
    u = np.einsum("ace,bdf->abcdef", e, e)
    w = sum(D[i, j] * odd(u, 2 * i, 2 * j + 1) for i, j in product(range(3), repeat=2))
    return u, w


def frac(x):
    return Fraction(float(x))


def norm(x):
    return frac(np.vdot(x, x).real)


def directed(x, key, matched):
    """Exact contrast for tag 0 by common colour symmetry. Trace out the old sender."""
    i, j = map(int, key)
    first_link = i if i < j else i - 1
    start = 0 if matched else first_link % 2
    end = abs(i - j) + (start != first_link % 2)
    y = np.zeros((3,) * 7, complex)
    np.moveaxis(y, i, 0)[0] = np.moveaxis(x, i, -1)
    for t in range(end):
        for a in range((start + t) % 2, 5, 2):
            y = (y + 1j * y.swapaxes(a, a + 1)) / (1 + 1j)
    hit = norm(np.moveaxis(y, j, 0)[0]) / norm(x)
    return (3 * hit - 1) / 2


def arm(x):
    n = norm(x)
    # Real inputs have zero mean of the imaginary ordered commutator.
    p = [norm(odd(x, i, i + 1)) / n for i in range(5)]
    q = [p[i] + p[i + 1] + norm(odd(x, i, i + 2)) / n for i in range(4)]
    assert len(set(q)) == 1
    return {
        "adjacent_odd": list(map(str, p)),
        "each_interior_ordered_mean": str(q[0]),
        "next_contact_triangle": {k: str(directed(x, k, False)) for k in TRIANGLE},
        "B_start_rectangle": {k: str(directed(x, k, True)) for k in RECTANGLE},
    }


def receipt():
    u, w = inputs()
    return {
        "chart": six_radii.chart(),
        "contrast": "3/2 times (tag pass minus blank pass), blank pass 1/3",
        "arms": {str(Fraction(t, 8)): arm(u + t * w / 8) for t in (0, -1, 1)},
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
