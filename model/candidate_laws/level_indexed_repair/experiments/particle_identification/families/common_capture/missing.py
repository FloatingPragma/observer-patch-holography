"""Sharp missing-energy/impulse comparison for the two measured common-catcher pairs."""

from fractions import Fraction as F
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
SOURCE = runpy.run_path(str(HERE / "parent_prices.py"))
A, B = F(1, 3), F(2, 3)


def total_energy(work, momentum):
    """Visible product total energy in the parent frame, with c=1."""
    assert momentum >= work > 0
    return (momentum * momentum + work * work) / (2 * work)


def difference(r, k):
    """Minimum missing-energy difference with reference momentum r and impulse cap k."""
    assert r >= 1 and 0 <= k <= F(1, 3)
    return total_energy(A, r - k) - total_energy(B, r + k)


def bound(k):
    return F(7, 12) - F(9, 2) * k + F(3, 4) * k * k


def main():
    # Verify the physical two rows on both receiving priorities.
    data = SOURCE["BASE"]["load"](SOURCE["TRI"] / "books.json.gz")
    for group in data["groups"]:
        for i, (site, x) in enumerate([(32674310, A), (33358343, B)]):
            row = group["cases"][f"{i}/2"]
            amounts = SOURCE["terminal_pair"](row, data["rim"])
            assert row["grants"] == [33363969, 33363969]
            assert (amounts[site][0], amounts[33363974][0]) == (x, 1)

    # Check the extremal configurations with positive candidate masses.
    for r in [F(1), F(101, 100), F(5, 4), F(2)]:
        reference = (r * r - 1) / 2
        assert reference >= 0 and (reference + 1) ** 2 - reference**2 == r**2
        for k in [F(0), F(1, 10), F(1, 3)]:
            first, second = total_energy(A, r - k), total_energy(B, r + k)
            assert first > A and second > B
            assert first**2 - (first - A) ** 2 == (r - k) ** 2
            assert second**2 - (second - B) ** 2 == (r + k) ** 2
            assert difference(r, k) == bound(k) + F(3, 4) * (r - 1) * (r + 1 - 6 * k)
            assert difference(r, k) >= bound(k)
    # At k=0 the second decay can shed a timelike, zero-net-momentum energy.
    assert difference(F(1), F(0)) == F(7, 12)
    assert 1 + total_energy(A, F(1)) == 1 + total_energy(B, F(1)) + F(7, 12)

    # Exact radical root k* = 3 - sqrt(74)/3, plus rational display brackets.
    u, v = F(3), F(-1, 3)
    assert 9 * (u * u + 74 * v * v) - 54 * u + 7 == 0
    assert 18 * u * v - 54 * v == 0
    lo, hi = F("0.1325582443"), F("0.1325582444")
    assert bound(lo) > 0 > bound(hi)
    # Requiring the same candidate mass forces E1-E0 = -1/3 exactly.
    # The corresponding root is 3-sqrt(70)/3.
    assert 9 * (u * u + 70 * v * v) - 54 * u + 11 == 0
    assert bound(F("0.2111332448")) > -F(1, 3) > bound(F("0.2111332449"))
    # For a common rest guide G=100, kinetic work at the sharp impulse
    # is no larger than k*²/(2G), even though its impulse exceeds 0.13.
    assert hi**2 / 200 < F(9, 100000)
    # Different reference species can reproduce both nominal pairs with no loss.
    r0, r1 = F(1), F(11, 6)  # reference rest energies, not momenta
    assert 4 * r0 + F(8, 3) == F(5, 2) * r1 + F(25, 12)
    print("Both native priorities: common Y=1, candidate X=1/3 and 2/3.")
    print("Zero net missing momentum requires E1-E0 >= 7/12.")
    print(
        "Equal hidden energies require an impulse of at least 0.1325582443 energy units/c."
    )
    print("A passive elastic guide can absorb this impulse for arbitrarily small work.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
