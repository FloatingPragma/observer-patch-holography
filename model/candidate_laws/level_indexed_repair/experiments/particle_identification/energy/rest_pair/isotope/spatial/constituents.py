"""Bound unequal packet masses using a common spatial grating and both observers' books."""

from fractions import Fraction as F
from itertools import combinations, permutations
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent


def reduced(m, reference):
    return m * reference / (m + reference)


def main():
    # The inverse mass is K*h². One grating fixes h across the three packets.
    # Permit each K to vary across its own independent interval.
    spatial = run_path(str(HERE / "read.py"))
    kinetic, common = spatial["main"]()
    bound, light, heavy = max(
        (kinetic[a][1] / kinetic[b][0], a, b) for a, b in permutations(kinetic, 2)
    )
    assert (light, heavy) == ("red", "higher")
    assert 1 < bound < F("1.000249")
    masses = run_path(str(HERE.parents[1] / "spectrum.py"))["readings"]()
    for a, b in combinations(masses, 2):
        q = b[0] / a[1]
        # For masses m, qm and reference y*m, reduced-mass ratio is
        # q(1+y)/(q+y). The largest allowed y decreases as q increases.
        limit = q * (bound - 1) / (q - bound)
        assert q > 16 and 0 < limit < F("0.000265")
        assert reduced(q, limit) == bound * reduced(F(1), limit)
        assert 2 * q / (q + 1) > F("1.88")
    assert common[0] < 1 < common[1]
    # Distinct two-body completions of the same relative-coordinate chamber.
    for m, reference in ((F(2), F(2)), (F(6, 5), F(6)), (F(1837, 1836), F(1837))):
        assert reduced(m, reference) == 1
        total = m + reference
        assert m**2 - total * m + total == 0
    # A held whole-pair recoil at unit momentum distinguishes the first two.
    assert F(1, 8) == 1 / (2 * (F(2) + F(2)))
    assert F(5, 72) == 1 / (2 * (F(6, 5) + F(6)))
    print("Maximum distinct-packet kinetic mass ratio:", spatial["show"]((1, bound), 10))
    print("Minimum heavier/lighter ratio among the three terrestrial targets exceeds 16.")
    print("A common binding reference would have to be lighter than 0.000265 of the lighter constituent.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for certification.")
    main()
