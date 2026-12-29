"""Check calibrated commands on ports.py and the charge controls exactly."""

from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from runpy import run_path
import numpy as np

HERE = Path(__file__).resolve().parent
REP = run_path(str(HERE.parents[1] / "baryon_binding/singlet/representation/check.py"))
G, one, phi = (REP[key] for key in ("G", "one", "phi"))
zeros, equal = REP["zeros"], REP["equal"]


def installed():
    spatial, colour, even, central = REP["blocks"]()
    cmd = REP["command_factory"]()
    REP["command_sectors"](spatial, colour, even, central, cmd)
    colour_pair = np.full(12, G(F(-1, 6)), dtype=object)
    assert REP["ports"].OPPOSITE[0] == 3
    for j in (0, 3):
        colour_pair[j] += one
    entries = (
        (cmd(colour_pair), 10 + 5 * phi, 4),
        (cmd(spatial[:, 2]), 80 + 80 * phi, 2),
        (cmd(central[:, 0]), G(1728), 2),
    )
    gram = zeros((13, 13))
    for a, rate2, rank in entries:
        equal(a.T, -a)
        equal(a @ a @ a, -a * rate2)
        assert -np.trace(a @ a) == rate2 * rank
        conjugate = G(rate2.a + rate2.b, -rate2.b)
        norm = rate2 * conjugate
        assert norm.b == 0 and norm.a != 0
        gram += (a.T @ a) * (conjugate / norm.a)
    for (a, _, _), (b, _, _) in combinations(entries, 2):
        equal(a @ b, zeros((13, 13)))
    equal(gram @ gram, gram)
    assert np.trace(gram) == G(8)
    a, _, _ = entries[0]
    probes = [1, 2, 4]
    minor = (a.T @ a)[np.ix_(probes, probes)]
    det = sum(
        minor[0, i] * (minor[1, j] * minor[2, k] - minor[1, k] * minor[2, j])
        for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1))
    )
    assert det == 50 + 50 * phi
    print(
        "Installed response ranks 4, 2, 2. Colour Gram determinant 50 + 50φ at 1, 2, 4."
    )


def witness(h):
    return sum((x * y * z) ** 2 for x, y, z in combinations(h, 3))


def controls():
    third, half = F(1, 3), F(1, 2)
    c = (2 * third, -third, -third, 0, 0)
    w = (0, 0, 0, half, -half)
    # Exhaustive within 3+2: each active block needs a zero.
    # Candidate central shifts are negatives of the unshifted weights.
    choices = []
    for zc, zw in product(set(-x for x in c[:3]), set(-x for x in w[3:])):
        h = tuple(
            x + y + z for x, y, z in zip(c, w, (zc,) * 3 + (zw,) * 2, strict=True)
        )
        if not witness(h):
            choices.append((zc, zw, h))
    assert len(choices) == 2 and all(zc == third for zc, _, _ in choices)
    (balanced,) = [h for _, _, h in choices if sum(h) == 0]
    assert tuple(x - y for x, y in zip(balanced, c, strict=True)) == (third,) * 3 + (
        0,
        -1,
    )
    assert witness(balanced) == 0
    weak_halves = (1, 0, 0, half, -half)
    assert witness(weak_halves) == F(1, 16)
    extra = balanced + (half, -half)
    assert sum(extra) == 0 and witness(extra) == F(5, 8)
    shifted = tuple(x + half for x in balanced)
    assert witness(shifted) > 0
    assert all(
        x - y == u - v
        for (x, u), (y, v) in combinations(zip(balanced, shifted, strict=True), 2)
    )
    print(
        "Signed colour third, weak 0 and -1. Rank-three and extra-singlet controls detected."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    installed()
    controls()
