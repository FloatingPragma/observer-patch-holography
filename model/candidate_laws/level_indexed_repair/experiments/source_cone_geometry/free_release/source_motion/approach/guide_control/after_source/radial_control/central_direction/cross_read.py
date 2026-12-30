"""Locate the two forks from cross-purchases at each actual detection."""

from fractions import Fraction as F
from itertools import combinations
import json
from math import acos, degrees, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
GEOM = run_path(str(HERE / "distortion.py"))
BASE = GEOM["BASE"]


def main():
    panels = BASE["M"]["load"](HERE / "cross.json.gz")
    angular = []
    held = []
    combined = []
    # The optimality lower bound comes from the far subchart. This explicit
    # rounded reconstruction supplies only a feasible upper bound for the union.
    witness = json.loads((HERE / "joined.json").read_text())
    coords = {int(k): v for k, v in witness["positions"].items()}
    worst = F(0)
    number = 0
    edges = set()

    def verify(ds):
        nonlocal worst, number
        homes = sorted({u for u, v in ds})
        number += 1
        for i, j in combinations(homes, 2):
            a, b = sorted((i % 10**6, j % 10**6))
            edges.add((a, b))
            squared = F(
                sum((x - y) ** 2 for x, y in zip(coords[a], coords[b], strict=True)),
                witness["units_per_work_length"] ** 2,
            )
            ratio = squared / ds[i, j]
            assert (1 - F(96537, 10**6)) ** 2 <= ratio <= (1 + F(96537, 10**6)) ** 2
            worst = max(worst, abs(sqrt(ratio) - 1))

    for dose in (96, 192):
        previous = BASE["M"]["load"](HERE.parent / f"books{dose}.json.gz")
        for width, box in panels.items():
            for src in previous[width]["trials"]["ring"].values():
                for prior in src["trials"].values():
                    verify(BASE["survey"](prior, dose, previous[width]["roster"]))
            for mode, records in box["trials"].items():
                for occ, arms in records.items():
                    for label, data in arms.items():
                        src = previous[width]["trials"][mode][occ]["trials"][label]
                        assert (
                            data["flight"] == src["flight"]
                            and data["zero"] == src["survey"]["zero"]
                        )
                        c, p, y, q, z = data["members"]
                        common = set(data["members"]) & set(src["survey"]["members"])
                        assert common in ({c, p, y}, {c, q, z})
                        for u in common:
                            assert (
                                data["columns"][str(dose)][str(u)]
                                == src["survey"]["columns"][str(u)]
                            )
                        ds = BASE["survey"](
                            {"survey": dict(data, columns=data["columns"][str(dose)])},
                            dose,
                            box["roster"],
                        )
                        local = BASE["survey"](src, dose, previous[width]["roster"])
                        assert all(
                            ds[i, j] == local[i, j] for i in common for j in common
                        )
                        angle_num = ds[y, c] + ds[z, c] - ds[y, z]
                        angle_den = 4 * ds[y, c] * ds[z, c]
                        assert angle_num**2 < angle_den
                        r = sqrt(ds[y, z])
                        az = degrees(acos(float(angle_num) / sqrt(angle_den)))
                        if mode == "ring":
                            verify(ds)
                            angular.append(az)
                            held.append(r)
                            combined.append(ds)
                        if dose == 192 and width == "18" and mode == "ring":
                            print(
                                occ,
                                int(label.split("/")[0]) % 10**6,
                                "YY",
                                ds[y, z],
                                r,
                                "at C",
                                az,
                            )
    print("all ring Y-Y", min(held), max(held), "C angles", min(angular), max(angular))
    assert len(combined) == 16 and number == 64 and len(edges) == 24
    assert 0.09653 < worst < 0.096537
    print(
        "All 64 ring distance tables, 24 distinct pairs, one nine-station chart. Largest relative error:",
        worst,
    )
    print(
        "one shared five-site chart for all crossing purchases: ppm",
        GEOM["tolerance"](
            combined, panels["18"]["trials"]["ring"]["1"]["15/2"]["members"]
        ),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
