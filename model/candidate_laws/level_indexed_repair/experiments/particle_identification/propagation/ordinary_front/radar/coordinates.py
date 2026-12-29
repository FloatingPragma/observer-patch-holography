"""Date a remote event by the two endpoint books and test relative clock rates."""

from bisect import bisect_left
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
radar = run_path(str(HERE / "read.py"))


def brackets(source_front, target_front):
    return {
        j: (u, bisect_left(source_front, j) + 1)
        for j, u in enumerate(target_front, 1)
        if u > 0 and j <= source_front[-1]
    }


def slopes(points, start, end):
    u, v = points[start]
    w, z = points[end]
    return Fraction(w - v, end - start), Fraction(z - u, end - start)


def all_slopes(points):
    pairs = [slopes(points, i, j) for j in points for i in points if i < j]
    return max(low for low, _ in pairs), min(high for _, high in pairs)


def inspect(path, row):
    fronts = []
    on, off = (row["shots"][key] for key in ("marked", "erased"))
    for who in ("S", "T"):
        _, front = radar["receipts"](
            on["endpoints"][who], off["endpoints"][who], row["bit"], on["clearance"]
        )
        fronts.append(front)
    points = brackets(*fronts)
    radii2 = [v - u for u, v in points.values()]
    assert all(u < v for u, v in points.values())
    # The claimed bounds use only the two local credit-report arrays.
    # Erasing the bit leaves both arrays identical.
    quiet = [off["endpoints"][s]["peer"] for s in ("S", "T")]
    assert brackets(*quiet) == points
    if path == "near":
        assert (len(points), min(radii2), max(radii2)) == (1731, 1, 17)
        assert points[10] == (3, 16)
        assert slopes(points, 1734, 1735)[0] == 2
        assert slopes(points, 1735, 1737)[1] == Fraction(1, 2)
    else:
        assert path == "far"
        assert (len(points), min(radii2), max(radii2)) == (70, 40, 251)
        assert list(points) == list(range(46, 116))
        assert [points[j] for j in (46, 106, 115)] == [(6, 248), (564, 643), (751, 791)]
        prefix = {j: uv for j, uv in points.items() if j < 115}
        assert all_slopes(prefix) == (Fraction(159, 17), Fraction(637, 60))
        # Exhibit one strict affine dating of all the earlier brackets.
        rate = Fraction(10)
        lo = max(u - rate * j for j, (u, v) in prefix.items())
        hi = min(v - rate * j for j, (u, v) in prefix.items())
        assert lo < hi
        offset = (lo + hi) / 2
        assert all(u < offset + rate * j < v for j, (u, v) in prefix.items())
        early = slopes(points, 46, 106)[1]
        late = slopes(points, 106, 115)[0]
        assert all_slopes(points) == (late, early)
        assert late / early == Fraction(720, 637)
        print(
            f"Far: earlier affine witness t={offset}+10j; late/early >= {late / early}."
        )
    print(
        f"{path}: {len(points)} remote events, half-widths {Fraction(min(radii2), 2)} to {Fraction(max(radii2), 2)} caller credits."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for path, row in radar["load"](HERE / "books.json.gz")["rows"].items():
        inspect(path, row)
