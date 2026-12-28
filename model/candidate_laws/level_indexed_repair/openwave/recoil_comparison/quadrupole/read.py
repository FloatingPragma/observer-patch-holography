"""Decode the paid angular controls and verify the independent gradient calculation."""

import argparse
from fractions import Fraction as F
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
GUIDE = (
    HERE.parents[2] / "experiments/particle_identification/matter/spin/turn_aperture"
)


def aperture_readings():
    old = json.loads(gzip.decompress((GUIDE / "books.json.gz").read_bytes()))
    new = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    reader = runpy.run_path(str(GUIDE / "read.py"))
    geometry, roster = old["design"], old["rosters"]
    _, group, stars = reader["group_and_stars"]()
    opposite = [
        next(j for j, other in enumerate(stars) if star.isdisjoint(other))
        for star in stars
    ]
    axes = [i for i in range(12) if i < opposite[i]]
    assert len(axes) == 6 and tuple(geometry["turn"]) in group
    catcher, clock, last = (geometry[k] for k in ("detector", "clock", "last"))

    def decode(bank, power, v, setting):
        pages = bank[f"{power}/{v}/{setting}"]
        source = geometry["sources"][v] if v >= 0 else None
        path, hit = reader["flight"](pages, roster, source, catcher, clock, last)
        if v >= 0:
            guide = geometry["guides"][power][v]
            assert path[: len(guide)] == guide
            assert path[-1] == (catcher if hit else guide[-1])
        else:
            assert not path and not hit
        return int(hit)

    blind = 0
    for power in range(5):
        for i in axes:
            for hemisphere in range(12):
                assert (
                    sum(
                        decode(old["books"], power, v, hemisphere)
                        for v in (i, opposite[i])
                    )
                    == 1
                )
                blind += 1

    tables = []
    for power in range(2):
        table = [
            [
                sum(decode(new, power, v, gate) for v in (i, opposite[i]))
                for gate in axes
            ]
            for i in axes
        ]
        for v in range(12):
            assert decode(new, power, v, "all") == 1
            assert decode(new, power, v, "none") == 0
        assert decode(new, power, -1, "all") == 0
        tables.append(table)
    direct, held = tables
    assert direct == [[2 * int(i == j) for j in axes] for i in axes]
    destinations = [
        min(geometry["turn"][i], opposite[geometry["turn"][i]]) for i in axes
    ]
    assert held == [direct[axes.index(j)] for j in destinations]
    assert sorted(destinations) == axes
    assert len(new) == 194
    return dict(
        level=geometry["level"],
        catcher=catcher,
        sciencePayer=last,
        closingPayer=clock,
        previousHemisphereTies=blind,
        sourceWindows=len(new),
        axisRepresentatives=axes,
        heldDestination=destinations,
        directHitsOutOfTwo=direct,
        heldHitsOutOfTwo=held,
    )


def arithmetic():
    # Gram matrix of the trace-free dyads, Frobenius inner product.
    gram = [[F(2, 3) if i == j else F(-2, 15) for j in range(6)] for i in range(6)]
    for i in range(6):
        for j in range(6):
            projection = F(i == j) - F(1, 6)
            assert gram[i][j] == F(4, 5) * projection
    y = [7, -4, 13, 1, -9, -8]
    assert sum(y) == 0
    assert [F(5, 4) * sum(g * a for g, a in zip(row, y)) for row in gram] == y
    # Synthetic common-scale check with an unknown monopole and m-linear nuisance.
    e, g, d, q = F(3, 2), F(7, 11), F(4, 3), F(13, 23)

    def splitting(sign, m):
        rank_two = (1 if abs(m) == 1 else -2) * e * sign * g * q / 6
        return 7 + 2 * sign + (4 - 5 * sign) * m + rank_two

    def alignment(sign):
        return ((splitting(sign, 1) + splitting(sign, -1)) / 2 - splitting(sign, 0)) / 3

    delta = (alignment(1) - alignment(-1)) / 2
    charge_work = e * g * d * d * F(2, 3)
    for common_gain in (F(1), F(3, 11), F(71, 2)):
        assert 4 * d * d * (common_gain * delta) / (common_gain * charge_work) == q

    # Legendre polynomials as functions of the squared directional cosine.
    def even_patterns(z):
        return (3 * z - 1) / 2, (35 * z * z - 30 * z + 3) / 8

    for z, expected in [(F(1), F(1)), (F(1, 5), F(-1, 5))]:
        assert even_patterns(z) == (expected, expected)
    assert even_patterns(F(0)) == (F(-1, 2), F(3, 8))
    p2_max, p4_min = even_patterns(F(1, 100))
    assert p2_max == -F(97, 200) and p4_min == F(5407, 16000)
    assert (p4_min - p2_max) / 2 == F(13167, 32000)
    lower = 4 * F("9.99995") ** 2 * F("0.00071424")
    upper = 4 * F("10.00005") ** 2 * F("0.00071425")
    assert F("0.285693") < lower < F("0.285699") < upper < F("0.285703")
    return dict(gradientRank=5, perpendicularP2="-1/2", perpendicularP4="3/8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions to verify the comparisons")
    result = aperture_readings() | arithmetic()
    raw = json.dumps(result, sort_keys=True, indent=2) + "\n"
    target = HERE / "readings.json"
    if args.record:
        with target.open("x") as f:
            f.write(raw)
    assert raw == target.read_text()
    print(json.dumps(result))
