"""What the signs between B's coarse readings require of an isolated clock."""

from cmath import exp, tau
from fractions import Fraction
from itertools import accumulate, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READER = run_path(str(HERE / "read.py"))
BOUNDS = run_path(str(HERE.parent / "return_phase/energy_intervals.py"))
SHAPES = ((1, 1, 1), (1, 2, 1))


def observed(row):
    """X at credits 3..27, and Z from the C marks at 9..27."""
    x = tuple(int(v > 0) for v in READER["signs"](row["raw"].hex())[2:27])
    marks = row["incoming"][8:27]
    assert len(x) == 25 and len(marks) == 19 and min(marks) > 0
    z = {m % 3 for m in marks}
    assert z in ({0}, {1})
    return x, z.pop()


def check_word(x):
    w = x[:12:3]
    assert x == tuple(w[i//3 % 4] if i % 3 == 0 else 0 for i in range(25))
    if not any(w):
        return w, 0, (0, 0)
    d = next(k for k in (1, 2, 4) if w[k:] + w[:k] == w)
    half = []
    for shape in SHAPES:
        times = tuple(accumulate(8*shape, initial=0))
        n = d*sum(shape)
        # Different recorded answers witness zero moments of the preparation.
        lags = {t-u for t, a in zip(times, x) for u, b in zip(times, x) if a != b}
        assert set(range(1, n))-lags == (set() if n == 3*d else set(range(2, n, 4)))

        # Independently replay the two proposed sharp predictors by Fourier sum.
        bands = range(3) if n == 3*d else (0, 2)
        levels = [i+j*d for j in bands for i in range(d)]
        assert Fraction(4*sum(levels), d*len(levels)) == 6-Fraction(2, d)

        def positive(t):
            return sum(
                abs(sum(exp(1j*tau*k*(t-j)/d) for k in levels)/len(levels))**2
                for j in range(d) if w[j]
            )

        assert all(abs(positive(t/sum(shape))-a) < 1e-12 for t, a in zip(times, x))
        half.append(positive(0.5))
    assert abs(half[1] - 9*half[0]) < 1e-12
    return w, d, half


def mean_candidates(probabilities, error):
    """Keep clock hypotheses consistent with a necessary mean bound."""
    data = tuple(map(Fraction, probabilities))
    e = Fraction(error)
    if len(data) < 3 or not 0 <= e <= 1 or any(not 0 <= p <= 1 for p in data):
        raise ValueError("Need three or more probabilities and an absolute error")
    bounds = {"111": (Fraction(1, 3), Fraction(160, 81)), "121": (Fraction(1, 2), 1)}
    g = max(abs(a-b) for a, b in zip(data, data[2:])) - 2*e
    if g <= 0:
        return set(bounds)
    mean = sum(data)/len(data)
    return {shape for shape, (centre, radius) in bounds.items()
            if abs(mean-centre) <= e + radius/(len(data)*g)}


def tolerance():
    """Bound the half-group probabilities without exact energy equality."""
    from flint import arb

    pi = arb.pi()
    mesh = 64
    for j in range(6*mesh+1):
        x = arb(j)/mesh
        u, v = 2*pi*x/3, pi*x/2
        first = (
            (pi*(x-1)/3).cos() + 3*(x-1)/4 - arb(66)/100
            + 25*u.cos()/36 + 2*(2*u).cos()/9
            + 19*u.sin()/100 + (2*u).sin()/20
        )
        second = (
            (2*v).cos() + 5*(x-1)/2 - arb(99)/100
            + 15*v.cos()/8 + 5*(3*v).cos()/8
            + 5*v.sin()/2 - 3*(3*v).sin()/10
        )
        # Linear interpolation with |second derivative| below 48.
        assert first > arb(48)/(8*mesh**2)
        assert second > arb(48)/(8*mesh**2)
    slip = 2*pi*11/10/200
    assert 1-2*(arb(66)/100-arb(3)/40-slip)**2 < arb(2)/5
    assert (arb(99)/100-arb(1)/4-slip)**2 > arb(49)/100


def panels():
    complete = set(product(product((0, 1), repeat=4), (0, 1)))
    counts = {}
    for kind in ("train", "new", "held"):
        for (level, turn, decreasing), rows in READER["panel"](kind).items():
            data = [observed(row) for row in rows.values()]
            if level == 5:
                # The last three groups all go dark on the complete sphere.
                assert all(not any(x[-9:]) for x, _ in data)
                continue
            assert level == 202
            panel = {}
            for x, z in data:
                w, d, half = check_word(x)
                panel[w, z] = d, half
            counts[kind, turn, decreasing] = len(panel)
            if kind == "held":
                assert len(panel) == len(rows) == 16
                continue
            assert set(panel) == complete and len(rows) == 32
            assert sum(6-Fraction(2, d) for d, _ in panel.values() if d) == 32*5
            for i, expected in enumerate((1/18, 1/2)):
                assert abs(sum(h[i] for _, h in panel.values())/32-expected) < 1e-12
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print("Distinct readings on bounded panels:", panels())
    tolerance()
    for d in (1, 2, 4):
        print("Period", d, "proved on", BOUNDS["certificate"](2, d), "intervals")
