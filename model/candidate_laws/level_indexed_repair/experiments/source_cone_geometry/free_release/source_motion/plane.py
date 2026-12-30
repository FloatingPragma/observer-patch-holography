"""Retrospective exact Euclidean orbit-plane check on the existing work purchases."""

from itertools import combinations, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FLIGHT = run_path(str(HERE / "read.py"))


def minors(six):
    """Leading principal minors of 576 G, using six squared ranges in units of 1/288."""
    a, b, c, xy, xz, yz = six
    i, j, k = a + b - xy, a + c - xz, b + c - yz
    a, b, c = 2 * a, 2 * b, 2 * c
    return (
        a,
        a * b - i * i,
        a * b * c + 2 * i * j * k - a * k * k - b * j * j - c * i * i,
    )


def robust_at(six, change):
    """Every possible independent perturbation in the box is a convex mix of these corners."""
    for corner in product((-change, change), repeat=6):
        moved = [v + delta for v, delta in zip(six, corner, strict=True)]
        if min(minors(moved)) <= 0:
            return False
    return True


def check(panel):
    rows, buyers = FLIGHT["compare"](panel)
    c = panel["sources"][1]
    work = run_path(str(FLIGHT["SOURCE"].parents[1] / "read.py"))["calibration"](
        panel["survey"], buyers, panel["roster"]
    )[96]
    expected = {
        (788043, "C3"): ((374, 337, 282, 192, 282, 188), 60),
        (788043, "blank"): ((374, 337, 361, 192, 285, 191), 69),
        (12, "C3"): ((313, 282, 343, 192, 288, 191), 69),
        (12, "blank"): ((313, 282, 189, 192, 288, 193), 49),
    }
    count = 0
    for h, paths, matched, _, _ in rows:
        suffix = h % 1_000_000
        if suffix not in (12, 788043):
            continue
        assert matched and paths[0][:3] == paths[1][:3]
        for name, path in zip(FLIGHT["ARMS"], paths, strict=True):
            points = [c, *path[:3]]
            assert len(set(points)) == 4 and set(points) <= set(buyers)
            scaled = [288 * work[u, v] for u, v in combinations(points, 2)]
            assert all(n.denominator == 1 for n in scaled)
            six = tuple(n.numerator for n in scaled)
            want, margin = expected[suffix, "blank" if name == "direct" else name]
            assert six == want
            principal = minors(six)
            assert min(principal) > 0
            assert robust_at(six, margin) and not robust_at(six, margin + 1)
            count += 1
            print(
                suffix,
                name,
                "six",
                six,
                "minors(576 G)",
                principal,
                "margin/288",
                margin,
            )
    assert count == 6


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = FLIGHT["load"](HERE / "books.json.gz")
    assert set(data) == {"14", "18"}
    for width, panel in data.items():
        print("Collar width", width)
        check(panel)
