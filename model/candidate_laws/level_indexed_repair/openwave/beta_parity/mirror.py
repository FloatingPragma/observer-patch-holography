"""Recover the parity comparison solely from addressed native tickets."""
import argparse
from collections import Counter
from fractions import Fraction
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1] / "experiments/particle_identification/matter/spin/turn_aperture"
READER = runpy.run_path(str(SOURCE / "read.py"))


def counts(hits, stars, opposite, angle, launch, axis):
    # Rows are the two oriented turns. Columns are the two aperture settings.
    return [[sum(hits[turn, v, b] for v in stars[launch])
             for b in (axis, opposite[axis])] for turn in (angle, 5 - angle)]


def products(table):
    return table[0][0] * table[1][1], table[0][1] * table[1][0]


def read():
    data = json.loads(gzip.decompress((SOURCE / "books.json.gz").read_bytes()))
    layout, rosters = data["design"], data["rosters"]
    _, group, stars = READER["group_and_stars"]()
    turn = tuple(layout["turn"])
    assert turn in group
    opposite = [next(j for j in range(12) if stars[i].isdisjoint(stars[j])) for i in range(12)]
    assert all(turn[opposite[i]] == opposite[turn[i]] for i in range(12))
    hits = {}
    for key, books in data["books"].items():
        k, s, setting = key.split("/")
        if not setting.isdigit() or int(s) < 0:
            continue
        _, yes = READER["flight"](books, rosters, layout["sources"][int(s)],
                                  layout["detector"], layout["clock"], layout["last"])
        hits[int(k), int(s), int(setting)] = int(yes)
    assert len(hits) == 5 * 12**2
    summary = Counter()
    example = None
    # One representative of each antipodal source and analyser pair.
    axes = [i for i in range(12) if i < opposite[i]]
    for angle in (1, 2):
        for source in axes:
            for analyzer in range(12):
                observed = counts(hits, stars, opposite, angle, source, analyzer)
                mirror = counts(hits, stars, opposite, angle, opposite[source], analyzer)
                assert all(sum(row) == 6 for row in observed + mirror)
                assert mirror == [row[::-1] for row in observed]
                if analyzer not in axes:
                    continue
                u, v = products(observed)
                w, z = products(mirror)
                assert u * w == v * z
                summary["pairedComparisons"] += 1
                summary["singleLaunchContrasts"] += int(u != v)
                summary["changedByLeadSwap"] += int(u * z != v * w)
                for i, row in enumerate(observed):
                    for j, count in enumerate(row):
                        assert mirror[i][1-j] == count
                        summary["heldCounts"] += 1
                if example is None and sorted(row[0] for row in observed) == [2, 4]:
                    direct = [hits[0, analyzer, b] for b in (analyzer, opposite[analyzer])]
                    assert direct == [1, 0]
                    example = dict(turnPower=angle, launch=source, mirrorLaunch=opposite[source],
                                   analyzer=analyzer, opposedAnalyzer=opposite[analyzer],
                                   original=observed, mirror=mirror, directStandard=direct,
                                   naiveRatio=str(Fraction(u, v)),
                                   pairedRatio=str(Fraction(u*w, v*z)),
                                   exchangedRatio=str(Fraction(u*z, v*w)))
    assert example is not None
    return {"receiver": layout["detector"], "signalPayer": layout["last"],
            "closingPayer": layout["clock"], "physicalApertureBooks": len(hits),
            "comparisons": dict(summary), "example": example}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    path = HERE / "mirror.json"
    result = json.dumps(read(), indent=2) + "\n"
    if parser.parse_args().record:
        with path.open("x") as f:
            f.write(result)
    assert path.read_text() == result
    print(result)
