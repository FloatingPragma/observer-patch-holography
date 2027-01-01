"""Sharp-output witnesses and indistinguishable energy assignments. See ENERGY.md."""

from cmath import exp
from fractions import Fraction
from math import pi
from pathlib import Path
from runpy import run_path

R = run_path(str(Path(__file__).with_name("read.py")))


def distinguish(word, n):
    """One witness for each nonzero lag and a repeat at n."""
    assert len(word) >= 2 * n
    assert all(value == word[i % n] for i, value in enumerate(word))
    return [
        next(i + 1 for i in range(n) if word[i] != word[i + lag]) for lag in range(1, n)
    ]


def orbit():
    # The reference origin below is the first reading, not the first repair.
    words = set()
    panels = 0
    for held in (False, True):
        for key, mask, (a, b, _) in R["books"](held):
            if key[0] != 202 or mask not in R["MASKS"]:
                continue
            panels += 1
            data = []
            for observer in (a, b):
                word = tuple(observer.triple(i) for i in range(1, 28))
                distinguish(word, 12)
                distinguish(word[2::3], 4)
                words.add(word[:12])
                data.append(word)
            assert data[0][:-3] == data[1][3:]
    assert panels == 24
    base = tuple(int(t in (3, 6)) for t in range(1, 13))
    assert words == {base[k:] + base[:k] for k in (0, 3, 6, 9)}
    return panels, distinguish(base * 2, 12)


def probability(energies, steps, target):
    """Fourier clock, energies in h per output period, time in receipt units."""
    n = len(energies)
    return (
        abs(
            sum(
                exp(2j * pi * (j * target - e * steps) / n)
                for j, e in enumerate(energies)
            )
            / n
        )
        ** 2
    )


def alias():
    n = 12
    ladder = tuple(range(n))
    raised = tuple(e + n * (e == 1) for e in ladder)
    assert tuple(e % n for e in raised) == ladder
    assert tuple(Fraction(sum(row), n) for row in (ladder, raised)) == (
        Fraction(11, 2),
        Fraction(13, 2),
    )
    for row in (ladder, raised):
        for step in range(27):
            for target in range(n):
                assert (
                    abs(probability(row, step, target) - int(step % n == target))
                    < 1e-12
                )
    half = tuple(probability(row, 0.5, 0) for row in (ladder, raised))
    assert abs(half[0] - half[1]) > 0.01
    return half


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print("Panels and lag witnesses on the first word", orbit())
    print("Conditional half-step return probabilities", alias())
