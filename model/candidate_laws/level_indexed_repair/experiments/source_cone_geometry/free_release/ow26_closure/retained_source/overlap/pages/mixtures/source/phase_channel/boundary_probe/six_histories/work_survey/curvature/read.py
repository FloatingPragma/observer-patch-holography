"""Reconstruct six native bilateral work ranges and compare a held distance."""

from fractions import Fraction
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PRIOR = run_path(str(HERE.parent / "read.py"))
load = PRIOR["load"]
N = 96


def measured_shapes():
    reports = load(HERE / "books.json.gz")
    prior = load(HERE.parent / "books.json.gz")
    shapes = {}
    for width, data in reports.items():
        first = prior[width]
        roster, stations = data["roster"], data["stations"]
        z = stations[4]
        assert stations[:5] == first["landmarks"]
        assert stations[5] == next(
            h
            for h in roster[str(z)]["doors"]
            if h is not None and h not in stations[:5]
        )
        assert len(stations) == len(set(stations)) == 6
        assert set(data["cases"]) == {"/".join(h) for h in PRIOR["SIX"]["SECTOR"]}
        for name, case in data["cases"].items():
            reference = first["cases"][name]
            assert case["to_z"] == reference["ordinary"]["to_z"]
            dates = PRIOR["SIX"]["sums"](name.split("/"))
            for mode in ("before", "ordinary"):
                book = case[mode]
                old = (
                    reference["before"]
                    if mode == "before"
                    else reference["ordinary"]["book"]
                )
                assert all(book["local"][j] == v for j, v in old["local"].items())
                counts = {}
                for h, words in book["columns"].items():
                    counts[int(h)] = PRIOR["compare_books"](
                        words, book["local"], roster, stations
                    )
                    if int(h) in stations[:5]:
                        assert all(
                            words[j] == v for j, v in old["columns"][str(N)][h].items()
                        )
                assert set(counts) == set(stations)
                squared = tuple(
                    tuple(
                        Fraction(
                            counts[a][a] + counts[b][b] - counts[a][b] - counts[b][a],
                            3 * N,
                        )
                        for b in stations
                    )
                    for a in stations
                )
                assert all(squared[i][j] > 0 for i, j in combinations(range(6), 2))
                key = (
                    width,
                    ("before" if mode == "before" else "".join(map(str, dates))),
                )
                if key in shapes:
                    assert shapes[key] == squared
                shapes[key] = squared
    return shapes


# Two illustrative constant-curvature charts in upper half-space coordinates.
# The six positions were fitted once to each pre-report matrix at K = -36.
# Each row represents a point (x,y,z) with z>0. A common scale cancels.
EXAMPLE = {
    "3": [
        [0, 0, 1000000000],
        [-24718572, -78240213, 8155402],
        [-48858783, 74971929, 8237868],
        [93247462, 16480283, 8011323],
        [-6698458, -13885972, 1627863],
        [471770, 375143, 1168582],
    ],
    "5": [
        [0, 0, 1000000000],
        [-8088889203, 9812804407, 1246644202],
        [11023999780, 506399083, 973794247],
        [-3521086735, -10091753694, 889088181],
        [-19928450492, 59138922504, 5876776012],
        [185065745032, 228660775252, 99798446213],
    ],
}
CHART = run_path(str(HERE / "curvature.py"))


def cosh_bounds(lo, hi):
    return tuple(Fraction(v, CHART["UNIT"]) for v in CHART["entry_interval"](lo, hi))


def example_error(points, squares):
    maximum = 0
    for i, j in combinations(range(6), 2):
        p, q = points[i], points[j]
        inner = 1 + Fraction(sum((a - b) ** 2 for a, b in zip(p, q)), 2 * p[2] * q[2])
        for counts in range(1, 30):
            delta = Fraction(counts, 3 * N)
            lo = 36 * max(0, squares[i][j] - delta)
            hi = 36 * (squares[i][j] + delta)
            if cosh_bounds(lo, lo)[1] < inner < cosh_bounds(hi, hi)[0]:
                maximum = max(counts, maximum)
                break
        else:
            raise ValueError("Example chart outside survey tolerance")
    return maximum


def held_range(squares, result, name):
    lo, hi = result[name]["curvature"]
    box = CHART["gram_box"](squares, (-hi, -lo))
    block = CHART["minor"](box, range(4), range(4))
    cross = CHART["minor"](box, range(5), (0, 1, 2, 3, 5))
    assert block[0] * block[1] > 0 and cross[0] * cross[1] > 0
    correction = [a / b for a in cross for b in block]
    measured = tuple(Fraction(v, CHART["UNIT"]) for v in box[4][5])
    predicted = (measured[0] - max(correction), measured[1] - min(correction))
    if name == "spherical":
        assert predicted[0] > 1
        return "cosine above one"
    # Find consecutive integer squared-work counts bracketing the prediction.
    last = 0
    for count in range(1, 1000):
        square = Fraction(count, 3 * N)
        clo, chi = cosh_bounds(-hi * square, -lo * square)
        if chi < predicted[0]:
            last = count
        elif clo > predicted[1]:
            assert count == last + 1
            assert not (last <= 3 * N * squares[4][5] <= count)
            return (last, count)
    raise ValueError("No bound on the held prediction")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for (width, date), squares in measured_shapes().items():
        result = CHART["certify_chart"](squares)
        assert result["flat"] > 0 and not result["spherical"]["hemisphere"]
        assert all(result[name]["held_minors"] for name in ("spherical", "hyperbolic"))
        print(
            width,
            date,
            "K",
            [
                round(float(result[n]["curvature"][0]), 6)
                for n in ("spherical", "hyperbolic")
            ],
            "held",
            3 * N * squares[4][5],
            "sphere",
            held_range(squares, result, "spherical"),
            "hyperbolic",
            held_range(squares, result, "hyperbolic"),
            "example within",
            example_error(EXAMPLE[width], squares),
            "counts",
        )
