"""Certify the length inequalities needed for the smooth 3D examples on each measured panel."""

from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PANELS = run_path(str(HERE.parent / "records.py"))["panels"]


def main():
    lower, upper = F(77, 100), F(126, 100)
    a, rho = F(1, 32), F(1, 4096)
    delta, eta = F(1, 100), F(2, 100)
    radius, port_radius = a + rho, 2 * rho
    # At angular spacing >=30 degrees each other ray misses a port centre by
    # >= R/2; on the backwards half-plane its nearest point is the origin.
    assert radius / 2 > 4 * rho and radius + 2 * rho < F(1, 4)
    shortest_tube = lower - 2 * a
    detour = 2 * (1 - eta) * shortest_tube
    longest_trial = (1 + eta) * upper
    margin = eta * shortest_tube / 2 - 2 * delta * a
    deep_return = (1 - eta) * shortest_tube / 4
    assert margin > 0 and detour > longest_trial and deep_return > 4 * port_radius
    largest, smallest, tested = 0, None, set()
    for arm, dose, sites, _homes, sq, _marks, _prices in PANELS():
        edges = [sq[i, j] for i, j in combinations(sites, 2)]
        assert len(edges) == 66
        assert all(lower**2 < value < upper**2 for value in edges)
        lowest, highest = min(edges), max(edges)
        tested.add((arm, dose))
        smallest = lowest if smallest is None else min(smallest, lowest)
        largest = max(largest, highest)
        print(f"{arm:7} {dose:2}  squared extrema {str(lowest):>6}  {highest}")
    assert tested == {
        (arm, dose)
        for arm in ("B3/0", "B3/115", "B3/23", "C3/0", "blank/0")
        for dose in (24, 96)
    }
    assert (smallest, largest) == (F(11, 18), F(215, 144))
    print(
        f"All 660 ranges certified. Two crossings > {detour}, direct trial < {longest_trial}.\n"
        f"Edge sign margin > {margin}; a deep return costs > {deep_return}, "
        f"port diameter < {4 * port_radius}."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
