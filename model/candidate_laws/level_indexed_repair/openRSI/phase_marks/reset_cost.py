"""W's early records, a six-level reset, and two controls. Exact arithmetic."""

from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

SIX = run_path(str(Path(__file__).with_name("six_gaps.py")))
SIZE = 6
POSITIONS = range(SIZE)
IMAG = (0, 1)
ONE = (1, 0)
ZERO = (0, 0)


def witness():
    """Only worker 35, ordinary priority, 96 at each donor, bid 3."""
    free = None
    probes = {}
    for folder, digest in SIX["ARCHIVES"].items():
        data = decompress((SIX["RELEASE"] / folder / "books.json.gz").read_bytes())
        assert sha256(data).hexdigest() == digest
        words, rows = json.loads(data)
        for priority, n, bid, date, amount, mark, _, pages in rows:
            if (priority, n, bid) != (False, 96, 3):
                continue
            w = bytes.fromhex(words[pages[35]])
            if not amount:
                assert not date and free is None
                free = w
            elif amount == 3 and 25 <= date <= 36:
                assert mark == 2 * date - 1 and date not in probes
                probes[date] = w
    assert free and set(probes) == set(range(25, 37))
    assert all((v >= 251) == (j % 2 == 0) for j, v in enumerate(free[:72]))
    bits = []
    for date in range(25, 37):
        cut = 2 * date - 1
        word = probes[date]
        assert word[:cut] == free[:cut] and word[cut] < 251
        bits.append(SIX["answer"](word[cut:])[1])
    assert bits == [0, 0, 1, 0, 0, 0] * 2
    # Delay d accepts one of six positions. The seventh repeats the first.
    for d in POSITIONS:
        assert bits[d : d + 7] == [int((j + d) % SIZE == 2) for j in range(7)]
    print("W, bid 3, second bits", "".join(map(str, bits)))


def fourier():
    # zeta = exp(-2 pi i/6), zeta^2 = zeta - 1. Store x + y*zeta.
    roots = [(1, 0)]
    for _ in range(5):
        x, y = roots[-1]
        roots.append((-y, x + y))
    for d in POSITIONS:
        terms = [roots[d * k % SIZE] for k in POSITIONS]
        assert tuple(map(sum, zip(*terms, strict=True))) == (SIZE * (d == 0), 0)
    assert sum(Q(k, SIZE) for k in POSITIONS) == Q(5, 2)
    # Half-step yes probabilities (a + b*sqrt(3))/18 in delay order.
    numerators = ((1, 0), (4, 2), (4, 2), (1, 0), (4, -2), (4, -2))
    assert tuple(map(sum, zip(*numerators, strict=True))) == (18, 0)
    # Twice cos((2d-3)pi/6) in units sqrt(3).
    for (a, b), sign in zip(numerators, (0, 1, 1, 0, -1, -1), strict=True):
        assert a > 0 and a * a > 3 * b * b
        assert (2 * a - 3 * sign * b, 2 * b - sign * a) == (2, 0)


def meter(state, spectator):
    """Energy change for a replacement specified in a rotated basis, in gap units."""
    # Basis vectors 0 and 1 are (e0+e1)/sqrt(2), (3+4i)(e0-e1)/(5 sqrt(2)).
    x, y = state.get(0, ZERO)
    u, v = state.get(1, ZERO)
    a = x - Q(3 * u - 4 * v, 5)
    b = y - Q(4 * u + 3 * v, 5)
    energy = (a * a + b * b) / 2
    norm = 0
    for k, (x, y) in state.items():
        weight = x * x + y * y
        norm += weight
        if k >= 2:
            energy += k * weight
    before = Q(5, 2) + spectator
    after = energy / norm + spectator
    return after - before


def replacements():
    """Reconstruct the centered energy from 36 matched changes per control."""
    for spectator in (Q(0), Q(13, 4), Q(10**6)):
        diag = [meter({j: ONE}, spectator) for j in POSITIONS]
        assert diag == [-2, -2, Q(-1, 2), Q(1, 2), Q(3, 2), Q(5, 2)]
        off = {}
        for i, j in combinations(POSITIONS, 2):
            midpoint = (diag[i] + diag[j]) / 2
            real = meter({i: ONE, j: ONE}, spectator) - midpoint
            imag = midpoint - meter({i: ONE, j: IMAG}, spectator)
            if real or imag:
                off[i, j] = real, imag
        assert off == {(0, 1): (Q(-3, 10), Q(-4, 10))}
        # The only nondiagonal block has equal diagonal and coupling modulus 1/2.
        assert sum(x**2 for x in off[0, 1]) == Q(1, 4)
        least = min(diag[0] - Q(1, 2), *diag[2:])
        assert -least == Q(5, 2)
        print("Spectator excitation", spectator, "maximum drop", -least)


def hidden_at_samples():
    """The 18-level example. Moments fix all inner products via fourier()."""
    mass = {}
    missing = Q(0)
    for r in POSITIONS:
        conditional = (
            Q(10 + r * r + 6 * r, 72),
            Q(26 - r * r, 36),
            Q(10 + r * r - 6 * r, 72),
        )
        levels = (r, r + 6, r + 12)
        assert min(conditional) > 0
        for power, moment in enumerate((1, 6, 46)):
            assert (
                sum(p * k**power for k, p in zip(levels, conditional, strict=True))
                == moment
            )
        for k, p in zip(levels, conditional, strict=True):
            mass[k] = p / SIZE
        # Fraction outside the six answer spaces after half a step.
        left, middle, right = conditional
        missing += 16 / (1 / left + 4 / middle + 1 / right) / SIZE
        # H^2 psi_0 cannot belong to the span of all psi_j and H psi_j.
        k, mid, m = levels
        assert k**2 - 2 * mid**2 + m**2 == 72
    assert len(mass) == 18 and sum(mass.values()) == 1
    # B = sum |H psi_j><H psi_j|/6. Each psi_j has a single nonzero overlap.
    total = sum(k * p for k, p in mass.items())
    hidden = total**2 / 6
    assert total == hidden == 6
    print("18 levels, total", total, "sampled remainder", total - hidden)
    assert 1 - missing == Q(11617, 19440) < Q(3, 5)
    print("18 levels, sum of six half-step probabilities", 1 - missing)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    witness()
    fourier()
    replacements()
    hidden_at_samples()
