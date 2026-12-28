"""Isotropic orbital multiplets, including a rotationally invariant spin-one doublet."""

from collections import defaultdict
from fractions import Fraction as Q


def linear_lines(twice_spin, coupling):
    """Normalized dipole strength after an isotropic l=0 to l=1 preparation."""
    if twice_spin < 0 or int(twice_spin) != twice_spin:
        raise ValueError("Use a nonnegative integer for twice the spin.")
    s = Q(twice_spin, 2)
    weights = defaultdict(Q)
    for twice_j in range(abs(2 - twice_spin), twice_spin + 3, 2):
        j = Q(twice_j, 2)
        shift = coupling * (j * (j + 1) - 2 - s * (s + 1)) / 2
        weights[shift] += (2 * j + 1) / (3 * (2 * s + 1))
    return dict(weights)


def moments(lines):
    return tuple(sum(w * f**r for f, w in lines.items()) for r in range(4))


def main():
    for n in range(41):
        s = Q(n, 2)
        for a in (Q(-3, 7), Q(0), Q(5, 4)):
            lines = linear_lines(n, a)
            assert moments(lines) == (
                1,
                0,
                Q(2, 3) * a**2 * s * (s + 1),
                -(a**3) * s * (s + 1) / 3,
            )
            if n >= 2 and a:
                assert len(lines) == 3 and min(lines.values()) >= Q(1, 9)
                f1, f2, f3 = sorted(lines)
                assert min(f2 - f1, f3 - f2) >= abs(a)
    half = linear_lines(1, Q(2))
    assert half == {Q(-2): Q(1, 3), Q(1): Q(2, 3)}
    spin_one = linear_lines(2, Q(1))
    assert spin_one == {Q(-2): Q(1, 9), Q(-1): Q(1, 3), Q(1): Q(5, 9)}
    quadratic = defaultdict(Q)
    for eigen, weight in spin_one.items():
        shifted = 1 + Q(3, 2) * (eigen + 2) * (eigen - 1)
        quadratic[shifted] += weight
    assert dict(quadratic) == half
    assert linear_lines(1, Q(0)) == linear_lines(2, Q(0)) == {0: 1}
    # A second independently identified orbital l=2 would allow J=1,2,3 on
    # the spin-one rival. No redistribution by degeneracy gives 2/5 and 3/5.
    dims = [3, 5, 7]
    sums = {sum(n for i, n in enumerate(dims) if mask & (1 << i)) for mask in range(8)}
    assert sums.isdisjoint({6, 9})
    print("Linear isotropic spin-half branches: +1 (2/3), -2 (1/3).")
    print(
        "A nonlinear rotational scalar at spin one gives the same complete doublet and baseline."
    )
    print("At l=2 no grouping of that rival's 3, 5, 7 substates gives 6 and 9 of 15.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
