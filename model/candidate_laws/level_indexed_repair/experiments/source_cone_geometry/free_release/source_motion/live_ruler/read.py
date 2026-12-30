"""Read free transfers, bilateral work lengths and the geometry of both fork directions."""

from fractions import Fraction as F
from math import asin, degrees, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
MOTION = run_path(str(HERE.parent / "read.py"))
METER = run_path(str(MOTION["SOURCE"].parents[1] / "read.py"))


def marginal_doors(cut, members, roster):
    def doors(books):
        # Check successive hands and signed labels at both ends of each surveyed edge.
        METER["counts"](books, roster, members, cut["local"])
        return tuple(
            sum(op % 8 == door for op in bytes.fromhex(books[s]))
            for s in sorted(books)
            for door in range(3)
        )

    quiet = doors(cut["blank"])
    return {
        n: {
            s: tuple(a - b for a, b in zip(doors(book), quiet, strict=True))
            for s, book in purchased.items()
        }
        for n, purchased in cut["columns"].items()
    }


def normal_fraction(ds, y, f, v, c):
    def dot(u, w):
        return (ds[y, u] + ds[y, w] - ds[u, w]) / 2

    ff, vv, cc = (ds[y, i] for i in (f, v, c))
    fv, fc, vc = (dot(u, w) for u, w in ((f, v), (f, c), (v, c)))
    plane = ff * vv - fv**2
    det = plane * cc - vv * fc**2 - ff * vc**2 + 2 * fv * fc * vc
    assert ff > 0 and plane > 0 and det > 0
    return det / (cc * plane)


def thresholds(squared):
    x, y, z = squared
    if not (x > y > z or x < y < z):
        return None
    # Certify the endpoints with rational outward rounding of all three roots.
    lo = [METER["root_lo"](v) for v in squared]
    err = F(1, 10**10)
    a, b = abs(lo[1] - lo[2]), abs(lo[0] - lo[1])
    assert min(a, b) > err
    return ((a - err) / (b + err), (a + err) / (b - err))


def check():
    prior = MOTION["load"](HERE.parent / "books.json.gz")
    results = []
    for archive in ("books", "held"):
        boxes = MOTION["load"](HERE / (archive + ".json.gz"))
        assert all(
            boxes["14"][k] == boxes["18"][k] for k in ("sources", "pairs", "trials")
        )
        if archive == "books":
            assert boxes["14"]["roster"] == boxes["18"]["roster"]
        for width, box in boxes.items():
            ref = prior[width]
            chart = box["roster"]
            rows, original_buyers = MOTION["compare"](ref)
            old = METER["calibration"](ref["survey"], original_buyers, ref["roster"])
            paths = {s: p for s, p, *_ in rows}
            for arm, trial in box["trials"].items():
                assert trial["formation"] == ref["arms"][arm]["formation"]
                assert trial["opening_bids"] == ref["arms"][arm]["bids"]
                for launcher, shot in trial["continuation"].items():
                    c, x, y, v, f = shot["stations"]
                    route = paths[x][MOTION["ARMS"].index(arm)]
                    assert x == int(launcher) and c == ref["sources"][1]
                    assert [
                        MOTION["flight"](x, p, chart) for p in shot["prefixes"]
                    ] == [route[:2], route[:3]]
                    assert route[:3] == [x, y, f if arm == "C3" else v]
                    cuts = shot["cuts"]
                    totals = {
                        k: marginal_doors(cut, shot["stations"], chart)
                        for k, cut in cuts.items()
                    }
                    assert all(
                        totals[k] == totals["cleared"]
                        for k in ("launch", "arrival_1", "arrival_2")
                    )
                    assert totals["before"] != totals["launch"]
                    for cut in ("before", "launch"):
                        for n, ds in METER["calibration"](
                            cuts[cut], shot["stations"], chart
                        ).items():
                            if arm == "blank" and cut == "before" and n in old:
                                assert all(
                                    val == old[n][edge] for edge, val in ds.items()
                                )
                            radii = tuple(ds[c, i] for i in route[:3])
                            zero = thresholds(radii)
                            # First step always inward. Donor and controls take opposite second steps.
                            assert radii[0] > radii[1]
                            assert (radii[2] < radii[1]) == ((arm == "C3") == (x != 12))
                            angle = normal_fraction(ds, y, f, v, c)
                            results.append(
                                (width, x % 10**6, arm, cut, n, radii, zero, angle)
                            )
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    rows = check()
    main = [r for r in rows if r[0] == "14" and r[3] == "launch"]
    for _, x, arm, _, n, radii, zero, angle in sorted(
        main, key=lambda r: (r[1], r[2], r[4])
    ):
        print(
            x,
            arm,
            n,
            "squared range numerators",
            *(int(v * 3 * n) for v in radii),
            "equal-speed duration ratio",
            f"{float(zero[0]):.5f}" if zero else "reversal",
            "minimum angle to radial axis",
            f"{degrees(asin(sqrt(angle))):.3f}",
        )
    print(
        "Both collars, primary and held purchases: all in-flight marginal door counts equal clearance."
    )
