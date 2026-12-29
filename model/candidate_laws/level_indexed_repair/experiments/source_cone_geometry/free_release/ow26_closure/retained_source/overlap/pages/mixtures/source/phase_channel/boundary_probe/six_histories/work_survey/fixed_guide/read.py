"""Identify the delivered date mixture from the W tetrahedron at fixed guide frequencies."""

from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE.parent / "read.py"))
load, cross = M["load"], M["cross"]


def read(width, r, dates, old):
    landmarks, roster = r["landmarks"], r["roster"]
    z = landmarks[-1]
    experiment = M["SIX"]
    ch = M["CHANNEL"]
    decoder = ch["date_decoder"](dates["tests"]["00/00"], z)
    assert set(r["cases"]) == {"/".join(h) for h in experiment["SECTOR"]}
    templates = {}
    for h, case in r["cases"].items():
        sums = experiment["sums"](h.split("/"))
        modes = case["settings"]
        assert ch["decode"](ch["receipts"](case["to_z"]), decoder) == sums
        assert case["to_z"] == old["cases"][h]["ordinary"]["to_z"]
        # The ordinary words are independent of which source pair gave these two date sums.
        if sums[1] in templates:
            assert modes == templates[sums[1]]
        templates[sums[1]] = modes
    differences = {}
    readings = {}
    for code, modes in templates.items():
        five_edges = {}
        date_geometry = {}
        for mode, arm in modes.items():
            early, late = arm["early"], arm["late"]
            assert sorted(early + late) == sorted(modes["late"]["late"])
            assert len(early) == int(mode != "late")
            if early:
                assert (
                    early[0] == 25
                    if mode == "left"
                    else str(early[0]).endswith("576089")
                )
                assert len(M["TRACE"](early[0], arm["path"], roster)) > 1
            else:
                assert not arm["path"]
            book = arm["book"]
            date_geometry[mode] = M["geometry"](landmarks, roster, book, 96)
            counts = {
                int(k): M["compare_books"](b, book["local"], roster, landmarks)
                for k, b in book["columns"]["96"].items()
            }
            five_edges[mode] = [
                counts[i][i] + counts[j][j] - counts[i][j] - counts[j][i]
                for i, j in combinations(landmarks, 2)
            ]
        indices = range(10)
        residual = tuple(
            five_edges["right"][i] - five_edges["late"][i] for i in indices
        )
        assert residual == (0,) * 9 + (-int(width == "5" and code == 1),)
        assert date_geometry["late"][0] == date_geometry["right"][0]
        for h in landmarks:
            assert (
                modes["right"]["book"]["columns"]["96"][str(h)]
                != modes["late"]["book"]["columns"]["96"][str(h)]
            )
        readings[code] = date_geometry
    for mode in ("late", "left", "right"):
        differences[mode] = M["difference"](readings[1][mode], readings[2][mode])
    d0, dl = differences["late"], differences["left"]
    # The exact six-edge equality above implies D_right = D_late.
    # With a fixed marginal left-guide frequency q and u=P(11,left),
    # mean = M_12,late + q*(M_12,left-M_12,late) + p*D_late + u*(D_left-D_late).
    jac = cross(d0, dl)
    bounds = (
        (F(-1092, 10**10), F(-1090, 10**10))
        if width == "3"
        else (F(1116, 10**9), F(1118, 10**9))
    )
    assert bounds[0] < jac.lo <= jac.hi < bounds[1]
    # For independent settings u=p*q. At (pc, 1/2), choose a line of
    # direction (1,s) on which the derivative of each mean vanishes.
    # The mean is quadratic on this line, so opposed offsets match exactly.
    half = M["exact"](F(1, 2))
    minus = M["exact"](-1)
    span = M["exact"](F(1, 100))
    delta = tuple(b - a for a, b in zip(d0, dl, strict=True))
    d = tuple(a + half * b for a, b in zip(d0, delta, strict=True))
    g = M["difference"](readings[2]["left"], readings[2]["late"])
    pc = minus * cross(d, g) / cross(d, delta)
    slope = minus * cross(d, delta) / cross(g, delta)
    endpoints = [(pc - span, half - span * slope), (pc + span, half + span * slope)]
    for p, q in endpoints:
        assert 0 < p.lo <= p.hi < 1 and 0 < q.lo <= q.hi < 1
    print(
        "Independent (p,q) pairs giving identical means: "
        + ", ".join(f"({p.mid():.8f},{q.mid():.8f})" for p, q in endpoints)
    )
    signs = [v[0].sign() for v in differences.values()]
    assert signs == [1 if width == "3" else -1] * 3
    print(
        f"Collar {width}: date-11 minus date-12 (A,V) "
        + ", ".join(
            f"{k}=({v[0].mid():+.9f},{v[1].mid():+.9f})" for k, v in differences.items()
        )
    )
    print(
        f"det(D_late,D_left)={jac.mid():+.12g}. Both means identify p for any known guide marginals."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    old = load(HERE.parent / "books.json.gz")
    dates = load(HERE.parents[3] / "dates.json.gz")
    for width, r in load(HERE / "books.json.gz").items():
        read(width, r, dates[width], old[width])
