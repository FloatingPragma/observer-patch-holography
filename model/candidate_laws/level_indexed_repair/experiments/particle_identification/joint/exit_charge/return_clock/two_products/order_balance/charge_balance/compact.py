"""Classify compact, collector-grounded additive stock-and-door charges on the physical pairs.

For conservation at every ordinary paid half-service on every admitted stock/door
opening, charge/CLASSIFICATION.md gives F_u(n,h)=n q_u+b_u(h), up to constants.
The door difference is b_u(h+1)-b_u(h)=q_u-q_target. Its cyclic sum requires
3q_u=sum(q_v for v adjacent to u). Subtract the common collector stock slope,
set exterior stock slopes to zero, and impose EVERY working-site equation
including the outer rim. This collar starts at the twelve instrument registers,
not both lanes of their homes. Door offsets are determined up to local constants.

The integer elimination only uses forced zeroes and unit pivots. If its final
two-column equations are a*x+b*y=0, two rows imply det*x=det*y=0 by the
adjugate identity in ANY abelian group. Gcd 3 of their determinants therefore
puts x,y, and by back-substitution every original stock slope, in its 3-torsion.
That subgroup is an F_3-vector space. Row elimination over F_3 then works with
arbitrary elements of this subgroup as coefficients on the scalar nullspace
basis. The single basis vector is the independently assayed, oriented standard.
Thus every nonconstant stock/door variation is that pattern times a single
group element t with 3t=0. Every such t is allowed.
"""

from collections import Counter
from math import gcd
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PI = HERE.parents[5]
GEOM = runpy.run_path(str(PI / "photon/charge_assay/read.py"))
load, neighbours, working = (GEOM[k] for k in ("load", "neighbours", "working"))


def measured_standard():
    old = load(PI / "charge/books.json.gz")
    q, offsets = GEOM["CHARGE"]["calibrate"](old)
    for priority in (0, 1):
        for delay in (0, 1):

            def read(arm):
                probe = old["cases"][f"{priority}/{delay}/{arm}"]["probe"]
                return GEOM["CHARGE"]["read_meter"](probe, offsets)

            blank = read("blank")
            assert [
                (read(arm) - blank) % 3 for arm in ("neutral", "plus", "minus")
            ] == [0, 1, 2]
    return q, offsets


def catcher_receipts(data, standard):
    ring, rim = data["ring"], data["rim"]
    assert len(set(ring + rim)) == 12
    assert [standard.get(u, 0) for u in ring] == [0, 2, 0, 1, 0, 2]
    assert [standard.get(u, 0) for u in rim] == [2, 0, 0, 0, 0, 0]
    actual = set()
    for g in data["groups"]:
        if g["routed"]:
            continue
        for order, stages in g["cases"].items():
            awards = []
            for cuts in stages:
                got = []
                for cut in cuts:
                    entries = cut["words"]
                    for site in rim:
                        for word in bytes.fromhex(entries.get(str(site), "")):
                            assert (
                                3 <= word < 6
                            )  # A receipt leaves this catcher's door unchanged.
                            sender = g["roster"][str(site)][1][word - 3]
                            assert sender in ring and site in neighbours(sender)
                            door = neighbours(sender).index(site)
                            assert door in bytes.fromhex(entries[str(sender)])
                            got.append(rim.index(site))
                assert len(got) == 2 and len(set(got)) == 2
                awards.append(set(got))
                actual.update(rim[i] for i in got)
            assert awards == ([{2, 3}, {1, 4}] if order == "AB" else [{2, 4}, {1, 3}])
    assert actual == set(rim[1:5]) and all(standard.get(u, 0) == 0 for u in actual)
    return set(ring + rim)


def main():
    data = load(HERE / "books.json.gz")
    q, offsets = measured_standard()
    assert set(data["support"]) == set(q) and set(data["reporters"]) == set(offsets)
    ball = catcher_receipts(data, q)
    assert all(working(u) for u in ball)
    frontier = ball.copy()
    for radius in range(49):
        if radius == 12:
            assert set(q) - ball == {32676932}
        if radius == 13:
            assert set(q) | set(offsets) <= ball
        if radius < 48:
            frontier = {v for u in frontier for v in neighbours(u) if working(v)} - ball
            ball.update(frontier)

    residual, rim, holes = GEOM["peel"](ball)
    assert (len(ball), rim, holes, len(residual)) == (3880, 154, 17, 430)
    equations_at = ball | {v for u in ball for v in neighbours(u) if working(v)}
    assert len(equations_at) == 4034
    assert all(any(working(v) for v in neighbours(u)) for u in equations_at)
    assert all(
        (3 * q.get(u, 0) - sum(q.get(v, 0) for v in neighbours(u))) % 3 == 0
        for u in equations_at
    )
    # Stocks and every varying door offset of this particular standard fit inside the ball.
    for u, t in offsets.items():
        assert all(
            (t[(h + 1) % 3] - t[h] - q.get(u, 0) + q.get(v, 0)) % 3 == 0
            for h, v in enumerate(neighbours(u))
        )
    assert set(q) | {v for u in q for v in neighbours(u) if working(v)} == set(offsets)

    integer = GEOM["INTEGER"]
    remainder, rows = integer["reduce_units"](residual, neighbours, working)
    assert len(remainder) == 2 and len(rows) == 61
    assert gcd(*(abs(k) for row in rows for k in row)) == 1
    assert integer["determinant_gcd"](rows) == 3
    # Cross-check the scalar F_3 nullspace on the entire roster, including its exterior constraints.
    possible, _, _ = GEOM["peel"](ball, ternary=True)
    [generator] = GEOM["ternary_kernel"](possible)
    anchor = next(u for u in q if q[u] == 1)
    orientation = generator[anchor]  # ±1 is its own inverse in F_3.
    assert {u: k * orientation % 3 for u, k in generator.items()} == q
    assert Counter(q.values()) == {1: 18, 2: 18}
    print(
        "3,880 working registers and 154 exterior working equations; 17 grounded collector neighbours."
    )
    print(
        "430 after zero peeling; 61 equations in two unknowns, invariant factors 1 and 3."
    )
    print(
        "Every abelian readout is the paid 36-site pattern times one t with 3t=0, up to constants."
    )
    print(
        "All four actual product catchers receive zero grounded increment. The unused rim[0] has 2t."
    )
    print(
        "The standard fits at radius 13; radius 12 omits a nonzero slope, so admits only zero."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
