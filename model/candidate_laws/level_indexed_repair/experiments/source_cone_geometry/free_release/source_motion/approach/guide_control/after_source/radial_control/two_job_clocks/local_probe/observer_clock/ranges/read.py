"""Compare the actual fork cut and its bilateral paid surveys with the timed books."""

from fractions import Fraction as F
from math import acos, degrees, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RADIAL = HERE.parents[3]
CENTRE = run_path(str(RADIAL / "central_direction/read.py"))
ANGLE = CENTRE["BASE"]
CLOCK = run_path(str(HERE.parent / "read.py"))
OPT = CLOCK["OPTICS"]
load = ANGLE["M"]["load"]


def prefix(chart, book, jobs, timed, old):
    collateral = [old["trials"][f"15/{i}"]["next_service"] for i in range(jobs, 2)]
    for site, initial in book["prior"].items():
        assert (
            initial + "".join(j.get(site, "") for j in collateral)
            == timed["prior"][site]
        )
    events, tickets, order = OPT["books"](book["prior"], book["words"], chart)
    motors = {u for u in tickets if u[0] in book["drivers"]}
    path = OPT["ordinary"](15, tickets, motors)
    assert set(tickets) == motors | {u for u, v in path}
    route = ANGLE["RAY"]["path"](15, old["trials"][f"15/{jobs}"]["flight"], chart)
    assert [15] + [v[0] for u, v in path] == route
    assert path[-1][1][0] == book["landed"]
    if jobs == 2:
        fixed, baseline, parents = OPT["books"](timed["prior"], timed["words"], chart)
        for site, words in book["words"].items():
            assert timed["words"][site].startswith(words)
        assert tickets.items() <= baseline.items()
        assert all(
            fixed[node] == value and parents[node] == order[node]
            for node, value in events.items()
        )


def read_geometry(row, chart, dose):
    survey = row["survey"]
    p, y, f, o = survey["members"]
    distances = ANGLE["RAY"]["CAL"](
        dict(
            local=survey["local"],
            blank=survey["zero"],
            columns={str(dose): survey["columns"][str(dose)]},
        ),
        survey["members"],
        chart,
    )[dose]

    def gram(a, b):
        return (distances[y, a] + distances[y, b] - distances[a, b]) / 2

    def across(a, b):
        return gram(a, b) - gram(a, p) * gram(b, p) / gram(p, p)

    f2 = across(f, f)
    o2 = across(o, o)
    product = across(f, o)
    assert gram(p, p) > 0 and f2 > 0 and o2 > 0 and 0 < product and product**2 < f2 * o2
    # Positive Gram pivots give a nondegenerate four-station tetrahedron.
    return distances, (product**2 / (f2 * o2), f2, o2)


def angular_bound(entries):
    one, f_one, o_one = entries["1", "1"]
    two, f_two, o_two = entries["0", "2"]
    if one >= two:
        return None
    root = CENTRE["root_interval"]
    c1, c2 = root(one), root(two)
    s1, s2 = root(1 - one), root(1 - two)
    sin_difference = (s1[0] * c2[0] - c1[1] * s2[1], s1[1] * c2[1] - c1[0] * s2[0])
    assert sin_difference[0] > 0
    length = root(entries["1", "2"][1] / o_two)
    return length[0] * s1[0] / sin_difference[1], length[1] * s1[1] / sin_difference[0]


def verify(panel, meter, archive, width, dose):
    stats = {}
    changed = 0
    for guide, arms in panel["trials"].items():
        templates = {}
        for occ, source in arms.items():
            control = archive["trials"][guide][occ]
            assert (
                source["bids"] == control["bids"]
                and source["pulse"] == control["pulse"]
            )
            all_jobs = source["jobs"]
            p, y, f, o = all_jobs["2"]["survey"]["members"]
            expected = [p, o, f] if (guide, occ) == ("ring", "1") else [f, p, o]
            assert [all_jobs[str(i)]["landed"] for i in range(3)] == expected
            held = meter["trials"][guide][occ]
            for j, book in all_jobs.items():
                if dose == 192:
                    assert book["drivers"] == held["drivers"]
                    for k in ("echo/22", "withheld/22"):
                        prefix(panel["roster"], book, int(j), held["runs"][k], control)
                sq, shape = read_geometry(book, panel["roster"], dose)
                former = ANGLE["survey"](
                    control["trials"][f"15/{j}"], dose, archive["roster"]
                )
                if guide == "ring":
                    stats[occ, j] = shape
                    changed += sum(d != former[pair] for pair, d in sq.items()) // 2
                templates[occ, j] = sq
        if guide == "bypass":
            # The exits agree for each job count, although the purchased ranges differ.
            assert all(
                templates["0", str(i)] != templates["1", str(i)] for i in range(3)
            )
    assert (
        changed
        == {("14", 96): 32, ("18", 96): 29, ("14", 192): 32, ("18", 192): 36}[
            width, dose
        ]
    )
    boundary = angular_bound(stats)
    registered = {("14", 96): 15623650, ("18", 96): 5970859, ("18", 192): 114295637}
    if (width, dose) == ("14", 192):
        assert boundary is None and stats["1", "1"][0] > stats["0", "2"][0]
    else:
        digits = registered[width, dose]
        assert F(digits, 100000) < boundary[0] <= boundary[1] < F(digits + 1, 100000)
        assert F(51, 4) < boundary[0]
    show = (
        "no positive-time azimuth"
        if boundary is None
        else f"required ratio > {float(boundary[0]):.8f}"
    )
    angles = [degrees(acos(sqrt(stats[arm][0]))) for arm in (("1", "1"), ("0", "2"))]
    print(width, dose, "angles", *(f"{angle:.7f}" for angle in angles), show)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = load(HERE / "books.json.gz")
    reference = load(HERE.parents[1] / "return_pilot/meter.json.gz")
    for dose in (96, 192):
        unmetered = load(RADIAL / f"books{dose}.json.gz")
        for width, panel in data.items():
            meter = reference[width]
            for variant in ("echo", "withheld"):
                assert CLOCK["ratios"](
                    meter["roster"], meter["trials"]["ring"], variant, 22
                ) == (F(16, 3), F(51, 4))
            verify(panel, meter, unmetered[width], width, dose)
