"""Recover a complete far-receiver tape in source-launch units and bound its lines."""

from collections import Counter
from fractions import Fraction as Q
from math import cos, fsum, gcd, sin, tau
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READ = run_path(str(HERE / "read.py"))
F = READ["F"]


def one_cycle(d, source):
    gain, lower, upper = F["work_bounds"](d, source)
    marks, period = gain.numerator, gain.denominator
    target, workers = READ["setup"](d, source, True)
    opening = d["hands"] + [0]
    hands = opening.copy()
    hits = []
    last = 0
    for number in range(1, marks + 1):
        lo, hi = F["window"](number, gain, lower, upper)
        assert lo > last and 0 <= hi - lo <= 1
        # The work bounds permit no earlier hit and at most two candidates.
        deposits, _ = READ["counted"](d, source, workers, hands, lo - 1 - last)
        assert deposits[target] == 0
        for j in range(lo, hi + 1):
            deposits, _ = READ["counted"](d, source, workers, hands, 1)
            if deposits[target]:
                assert deposits[target] == 1
                hits.append(j)
                last = j
                break
        else:
            raise AssertionError("Empty held arrival window")
    deposits, _ = READ["counted"](d, source, workers, hands, period - last)
    assert deposits[target] == 0 and hands == opening
    assert len(hits) == marks and gcd(marks, period) == 1
    return hits, period


def check(d, source):
    hits, period = one_cycle(d, source)
    marks = len(hits)
    pairs = list(zip(hits, hits[1:] + [hits[0] + period], strict=True))
    gaps = Counter(b - a for a, b in pairs)
    # The mean and the period alone do not fix this gap histogram.
    assert gaps == {88226: 2254, 88227: 1}
    gain, lower, upper = F["work_bounds"](d, source)
    spread = 1 + (upper - lower - 1) / gain
    errors = [Q(t) - i / gain for i, t in enumerate(hits, 1)]
    assert max(errors) - min(errors) <= spread < 2
    for k in (marks - 1, marks, marks + 1):
        bound = Q(22, 7) * k * spread / period
        # At the middle bin the ideal phasors coincide. At the adjacent bins
        # they sum to zero. The centered phase error is at most pi*k*spread/D.
        if k == marks:
            assert (1 - bound**2 / 2) ** 2 > Q(999999995, 10**9)
        else:
            assert bound**2 < Q(5, 10**9)
        angles = [tau * ((k * t) % period) / period for t in hits]
        power = (
            fsum(cos(a) for a in angles) ** 2 + fsum(sin(a) for a in angles) ** 2
        ) / marks**2
        # Starting after the sole long gap leaves a geometric sum. Reduce
        # the arguments modulo D for accuracy near the line.
        step = (k * 88226) % period
        step = min(step, period - step)
        formula = (
            sin(tau * k / (2 * period)) / (marks * sin(tau * step / (2 * period)))
        ) ** 2
        assert abs(formula - power) < 1e-12
        print("k", k, "normalized detector power", format(power, ".12g"))
    print(
        d["level"],
        source - 15,
        "least source period",
        period,
        "arrivals",
        marks,
        "cyclic gaps",
        dict(sorted(gaps.items())),
        "long gap",
        next((a, b) for a, b in pairs if b - a == 88227),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for level in (3, 202):
        for source in (9, 21):
            check(F["books"](level), source)
