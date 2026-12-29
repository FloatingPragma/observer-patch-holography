"""One charged-lepton gauge representation and a three-product realization at X."""

from collections import Counter
from fractions import Fraction as F
from itertools import permutations
from pathlib import Path
import re
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[5]
OPT = LAW / "experiments/particle_identification/photon/charged_target/converted_pair"
CENSUS = LAW.parents[2] / "Lean/Screen/BaryonDimensionSix.lean"


def roster():
    source = CENSUS.read_text()

    def column(name):
        match = re.search(rf"def {name} : Fin 10 → ℤ := !\[([^\]]+)\]", source)
        assert match
        return list(map(int, match[1].split(",")))

    return list(zip(column("weak"), column("triality"), column("q6"), strict=True))


def colour_singlet():
    """Test the determinant tensor against a basis of the complexified Lie algebra."""
    eps = {}
    for perm in permutations(range(3)):
        inversions = sum(a > b for i, a in enumerate(perm) for b in perm[i + 1 :])
        eps[perm] = (-1) ** inversions
    assert sum(c * c for c in eps.values()) == 6
    for row in range(3):
        for col in range(3):
            action = Counter()
            for perm, coef in eps.items():
                for j, colour in enumerate(perm):
                    if colour == col:
                        out = (*perm[:j], row, *perm[j + 1 :])
                        action[out] += coef
            # A diagonal matrix unit gives eps; their differences vanish.
            # All six off-diagonal matrix units annihilate eps.
            assert action == (Counter(eps) if row == col else Counter())


def amplitudes(field, n):
    weak, _, h = field
    assert n in ((-1, 1) if weak else (0,))
    t, y = F(n, 2), F(h, 6)
    return t + y, t - y


def rates(amps, coherent):
    pairs = zip(*amps, strict=True)
    return tuple(sum(a) ** 2 if coherent else sum(x * x for x in a) for a in pairs)


def gauge_witness(fields):
    # Named census rows Q_L, L_L, d_R and e_R. All three colour factors are 3.
    qq, lepton, down, charged = (fields[i] for i in (0, 1, 3, 4))
    assert (qq, lepton, down, charged) == (
        (1, 1, 1),
        (1, 0, -3),
        (0, 1, -2),
        (0, 0, -6),
    )
    assert qq[0] + 2 * down[0] == lepton[0] and 3 * down[0] == charged[0]
    assert qq[2] + 2 * down[2] == lepton[2] and 3 * down[2] == charged[2]
    colour_singlet()
    for n in (-1, 1):
        target = amplitudes(lepton, n)
        parts = [amplitudes(qq, n), amplitudes(down, 0), amplitudes(down, 0)]
        assert tuple(map(sum, zip(*parts, strict=True))) == target
    left = [amplitudes(qq, -1), amplitudes(down, 0), amplitudes(down, 0)]
    right = [amplitudes(down, 0)] * 3
    assert rates(left, True) == rates([amplitudes(lepton, -1)], True) == (1, 0)
    assert rates(right, True) == rates([amplitudes(charged, 0)], True) == (1, 1)
    assert rates(left, False) == (F(1, 3), F(2, 3))
    assert rates(right, False) == (F(1, 3), F(1, 3))


def resolved_bound(fields):
    fractional = set()
    for field in fields:
        for n in (-1, 1) if field[0] else (0,):
            em, anti = amplitudes(field, n)
            if abs(em) in (F(1, 3), F(2, 3)):
                fractional.add((em, anti))
                assert 4 * anti**2 >= em**2
                # In units where one third has EM amplitude one.
                excess = 4 * (3 * anti) ** 2 - (3 * em) ** 2
                assert excess >= (3 if abs(3 * em) == 1 else 0)
    assert min(anti**2 / em**2 for em, anti in fractional) == F(1, 4)
    # In single-third photon units: diagonal strength and sum of off-diagonal
    # magnitudes. Their affine envelopes bound partially distinguishable paths.
    envelopes = []
    for parts in ((1, 1, 1), (2, 1)):
        diagonal = sum(x * x for x in parts)
        cross = sum(2 * x * y for i, x in enumerate(parts) for y in parts[i + 1 :])
        envelopes.append((diagonal, cross))
    assert envelopes == [(3, 6), (5, 4)]
    assert all(a + b == 9 for a, b in envelopes)
    # Two anti-up lower doublets and a conjugate down singlet: a mixed-sign
    # counterexample to the EM-only reading, attaining the odd-net bound.
    fake = [amplitudes(fields[5], -1)] * 2 + [amplitudes(fields[8], 0)]
    assert sum(q for q, _ in fake) == -1
    assert rates(fake, False) == (1, F(1, 3))


def run():
    catch = run_path(str(OPT / "opened_x_read.py"))
    data = catch["load"](OPT / "opened_x.json.gz")
    weights = catch["calibrate"](data["settings"])
    catch["flights"](data["flights"], weights)
    assert weights[catch["D"]] == -1 and weights[catch["X"]] == -3
    fields = roster()
    gauge_witness(fields)
    resolved_bound(fields)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run()
    print("Paid X catch verified. Uniform colour/weak/hypercharge actions match.")
    print(
        "Resolved fractional-only rates satisfy 4 R_minus ≥ R_plus; mixed-sign EM control is (1, 1/3)."
    )
