"""How accurately would three measured work lengths have to agree on a radial line?"""

from fractions import Fraction
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SHELL = HERE.parents[1] / "ow26_closure/retained_source/shell_balance"
RANGE = (
    SHELL / "wake/reporter/prepaid/exterior/stationary/circuit/held/radar/release_range"
)
R = run_path(str(RANGE / "read.py"))


def pair_prices(fresh, archived, chart, buyers, dose):
    """Complete the three original survey purchases and add the new purchase at 2."""
    quote = str(dose)
    meters = fresh["local"]
    quiet = R["counts"](fresh["blank"], chart, buyers, meters)
    extra = {}
    for h in buyers:
        if h == 2:
            words = fresh["centre"][quote]
        else:
            earlier = archived["columns"][quote][str(h)]
            words = {k: earlier[k] for k in meters if k != "7"}
            words["7"] = fresh["missing7"][quote][str(h)]
        counts = R["counts"](words, chart, buyers, meters)
        extra[h] = {v: counts[str(v)] - quiet[str(v)] for v in buyers}
    return {
        frozenset((u, v)): Fraction(
            extra[u][u] + extra[v][v] - extra[u][v] - extra[v][u], 3 * dose
        )
        for u, v in combinations(buyers, 2)
    }


def tolerance(squared):
    """Bounds for the smallest independent relative change making any triangle additive."""
    x, y, z = sorted(squared)
    scale = 10**12
    a, b, c = (R["root_lo"](v, scale=scale) for v in (x, y, z))
    step = Fraction(1, scale)
    # The threshold increases with the shorter two lengths and decreases with the longest.
    low = (a + b - c - step) / (a + b + c + step)
    high = (a + b + 2 * step - c) / (a + b + 2 * step + c)
    assert 0 < low <= high < 1 and high - low < 5 * step
    return low, high


def source_axis_bounds(archive):
    """Check the whole set of originally funded stations encountered strictly after B."""
    detector = SHELL / "marker_flights/bearings/detector"
    flights = R["load"](detector / "books.json.gz")
    follow = run_path(str(detector / "read.py"))["flight"]
    b, c = archive["sources"]
    assert flights["homes"] == [b, c]
    limits = []
    for guide in (0, 115, 23):
        trial = flights["rows"]["B3"]["trials"][str(guide) if guide else "None"]
        launch = trial["probes"]["20"]["signal"]
        ray = follow(20, launch, flights["roster"], [])
        arrivals = [v for _, v, _ in ray]
        assert arrivals.count(b) == 1
        tail = arrivals[arrivals.index(b) + 1 :]
        assert tail[0] == 2 and tail[-1] == c
        stations = set(tail).intersection(archive["members"])
        assert stations == {29, 18, c}
        survey = archive["rows"][f"B3/{guide}/20"][0]["survey"]
        for dose, d in R["calibration"](
            survey, archive["members"], archive["roster"]
        ).items():
            bounds = [
                tolerance([d[b, i], d[b, j], d[i, j]])[0]
                for i, j in combinations(sorted(stations), 2)
            ]
            assert min(bounds) > Fraction(24, 100)
            limits.append(min(bounds))
            print(
                "Post-B radial axis, guide",
                guide,
                "dose",
                dose,
                "minimum tolerance",
                f"{float(min(bounds)):.8f}",
            )
    assert len(limits) == 6
    print(
        "Three post-B stations, minimum over all six surveys",
        f"{float(min(limits)):.8f}",
    )


def main():
    data = R["load"](HERE / "books.json.gz")
    old = R["load"](RANGE / "books.json.gz")
    source_axis_bounds(old)
    b, c = data["sources"]
    sites = (2, 30, b, c)
    minima = {"incoming at B": [], "outgoing from B": []}
    circle_bounds = []
    for arm in ("B3/0", "B3/115", "B3/23"):
        fresh = data["rows"][arm]["cuts"]["0"]
        original = old["rows"][arm + "/20"][0]["survey"]
        for dose in (24, 96):
            d = pair_prices(fresh, original, data["roster"], sites, dose)
            # A line or a shortest-arc circle containing four distinct stations has
            # at least one additive triple, including when the signal goes around twice.
            triple_bounds = [
                tolerance([d[frozenset(edge)] for edge in combinations(triangle, 2)])[0]
                for triangle in combinations(sites, 3)
            ]
            assert len(triple_bounds) == 4 and min(triple_bounds) > Fraction(24, 100)
            circle_bounds.append(min(triple_bounds))
            for group, tri in (
                ("incoming at B", (30, b, 2)),
                ("outgoing from B", (b, 2, c)),
            ):
                sides = [d[frozenset(edge)] for edge in combinations(tri, 2)]
                lower, upper = tolerance(sides)
                minima[group].append(lower)
                print(
                    arm,
                    dose,
                    group,
                    "squared distances",
                    *(str(v) for v in sides),
                    "common fractional tolerance",
                    f"{float((lower + upper) / 2):.8f}",
                )
    print(
        "Circle exclusion on all four triples at both doses and three guides:",
        f"minimum tolerance bound {float(min(circle_bounds)):.8f}",
    )
    for group, bounds in minima.items():
        print(group, "minimum required across six surveys", f"{float(min(bounds)):.8f}")


if __name__ == "__main__":
    main()
