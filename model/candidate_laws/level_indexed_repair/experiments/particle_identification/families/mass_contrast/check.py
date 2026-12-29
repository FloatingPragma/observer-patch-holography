"""Check the measured turn control, the held quadrature and the finite analyzer."""

from fractions import Fraction as F
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def flag_control():
    flag = HERE.parent / "flags"
    readers = run_path(str(flag / "read.py"))
    with gzip.open(flag / "books-202.json.gz", "rt") as f:
        archive = json.load(f)
    checked = 0
    for vertex, star in archive["stars"].items():
        ring = star["ring"]
        for j in range(len(ring)):
            result = {}
            for turns in ("+", "-", "+-", "-+"):
                words = archive["cases"][f"{vertex}/{j}/{turns}/count"]
                readers["validate"](words, archive["rosters"])
                result[turns] = readers["count_readout"](
                    [words[str(2 * h + len(turns) % 2)] for h in ring]
                )
            assert result == {"+": (j + 1) % 5, "-": (j - 1) % 5, "+-": j, "-+": j}
            checked += 1
    assert checked == 60


def block(real, imag):
    # Exact real-integer representation of a Gaussian-integer matrix.
    return [a + [-x for x in b] for a, b in zip(real, imag, strict=True)] + [
        b + a for a, b in zip(real, imag, strict=True)
    ]


def multiply(a, b):
    return [
        [sum(x * y for x, y in zip(row, col, strict=True)) for col in zip(*b)]
        for row in a
    ]


def word(a, b):
    answer = a
    for factor in (a, b, b, a, b):
        answer = multiply(answer, factor)
    return answer


def imag_trace(a):
    n = len(a) // 2
    return sum(a[n + i][i] for i in range(n))


def control():
    real = [[4, 1, 0], [1, 4, 1], [0, 1, 4]]
    imag = [[0, 0, -1], [0, 0, 0], [1, 0, 0]]
    zero = [[0] * 3 for _ in range(3)]
    for heavy, expected in ((4, 6), (2, 0)):
        a = block([[1, 0, 0], [0, 2, 0], [0, 0, heavy]], zero)
        for sign in (1, -1):
            b = block(real, [[sign * x for x in row] for row in imag])
            assert imag_trace(word(a, b)) == sign * expected
    assert F(6, 3 * (5 * 8) ** 3) == F(1, 32000)
    # An unbalanced input can give a nonzero imaginary word with two modes.
    a, b = [[1, 0], [0, 3]], [[2, 1], [1, 2]]
    w = word(a, b)
    assert F(w[0][1] - w[1][0], 2) == -89  # input (1,i)/sqrt(2)


def analyzer():
    # The rational distribution matches a standard normal through degree six.
    counts = {0: 70, 1: 45, -1: 45, 2: 9, -2: 9, 3: 1, -3: 1}
    assert [sum(n * x**k for x, n in counts.items()) for k in range(7)] == [
        180 * m for m in (1, 0, 1, 0, 3, 0, 15)
    ]
    pairs = [(x, y, n * m) for x, n in counts.items() for y, m in counts.items()]
    second = 0
    for (a, b, i), (c, d, j), (e, f, k) in product(pairs, repeat=3):
        im = (a * c - b * d) * f + (a * d + b * c) * e
        second += i * j * k * im**2
    assert F(second, 180**6 * 8) == F(1, 2)  # each complex entry divided by sqrt(2)


def hierarchy(m):
    light, middle, heavy = m
    g, h = middle - light, heavy - middle
    variance = sum((x - sum(m) / 3) ** 2 for x in m)
    ratio = h / g
    reading = (g * h * (g + h)) ** 2 / variance**3
    assert (
        reading == F(27, 8) * ratio**2 * (1 + ratio) ** 2 / (1 + ratio + ratio**2) ** 3
    )
    return reading


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    flag_control()
    control()
    analyzer()
    pdg = run_path(str(HERE.parents[1] / "energy/rest_pair/spectrum.py"))["PDG"]
    masses = [F(value) for value, _ in pdg]
    corners = [
        hierarchy(
            [
                F(value) + sign * F(error)
                for (value, error), sign in zip(pdg, signs, strict=True)
            ]
        )
        for signs in product((-1, 1), repeat=3)
    ]
    assert F("0.01242769") < min(corners) <= max(corners) < F("0.01243027")
    assert hierarchy(masses) == hierarchy([5 * m + 2 for m in masses])
    assert hierarchy([F(1), F(2), F(3)]) == F(1, 2)
    print("Both opposite turn orders returned to all 60 starting flags.")
    print("Calibrated held quadrature: +/-1/32000; repeated mass: zero.")
    print(
        f"Terrestrial central mass inputs: squared gap product / variance sum cubed = {float(hierarchy(masses)):.8f}"
    )
