"""Use bilateral tickets to measure local credits and contact ranges at the recoil target."""

from fractions import Fraction as Q
import gzip
from itertools import combinations
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
parent = runpy.run_path(str(BENCH / "read.py"))
read_books = parent["prior"]["read_books"]
U = parent["U"]
DOORS = parent["DOORS"]


def archive(path):
    with gzip.open(path) as stream:
        return json.load(stream)


def measurements():
    parent["main"]()
    original = archive(BENCH / "books.json.gz")
    calibration = archive(BENCH.parent / "recurring_charge/books.json.gz")
    panels = []
    for priority, shots in enumerate(original):
        (roster,) = (
            p["roster"]
            for p in calibration["panels"]
            if p["priority"] == priority and not p["gap"]
        )
        links, relays, clocks = set(), set(), []
        for j in range(3):
            case = shots[f"2/{j}"]
            history = []
            for stage in ("source", "prep"):
                home, _ = read_books(case[stage], roster)
                history.extend(home.get(U, []))
            clock = sum(kind == "in" for kind, _, _ in history)
            clean = []
            for shot in case["shots"]:
                if shot["payer"] is None:
                    continue
                at_start, paid_in = read_books(shot["incident"], roster)
                at_end, paid_out = read_books(shot["out"], roster)
                ((donor, target, _),) = paid_in
                assert target == U and at_start[U] == [("in", donor, 0)]
                exits = [v for kind, v, tag in at_end[U] if kind == "out"]
                assert len(exits) == 2 and len(set(exits)) == 2
                assert paid_out == {(U, v, 0): 1 for v in exits}
                if donor in exits:
                    continue
                clean.append(donor)
                links.add((donor, U))
                for other in exits:
                    links.add((U, other))
                    relays.add((donor, U, other))
                # Both issues follow the incident receipt on this same home credit.
                assert len(at_end[U]) == 2
                clocks.append([donor, clock, clock + 1, exits])
            assert len(clean) == 1
        assert links == {(a, b) for v in DOORS for a, b in ((U, v), (v, U))}
        assert relays == {(a, U, b) for a in DOORS for b in DOORS if a != b}
        assert all(b not in roster[str(a)][0] for a, b in combinations(DOORS, 2))
        panels.append(clocks)
    assert panels[0] == panels[1]
    return panels[0]


def transmitted():
    """Source-on/off compares each recipient's own incoming words, including the bit."""
    panels = archive(HERE / "bit-books.json.gz")
    config = archive(BENCH.parent / "recurring_charge/books.json.gz")
    assert len(panels) == 18
    cells = set()
    for row in panels:
        priority, j, mode = row["priority"], row["j"], row["mode"]
        key = (priority, j, mode)
        assert key not in cells
        cells.add(key)
        (roster,) = (
            r["roster"]
            for r in config["panels"]
            if r["priority"] == priority and not r["gap"]
        )
        donor = DOORS[(j + 2) % 3]
        assert row["incident"] == donor
        author = row["author"]
        active = mode != "blocked"
        bit = int(mode != "erased")
        pay = parent["payments"]
        pay(roster, row["launch"], author, [donor], bit)
        pay(roster, row["hit"], donor, [U] if active else [], bit)
        outlets = [DOORS[j], DOORS[(j + 1) % 3]] if active else [DOORS[j]]
        pay(roster, row["exits"], U, outlets, bit if active else 0)
    assert cells == {
        (r, j, m)
        for r in (0, 1)
        for j in range(3)
        for m in ("marked", "erased", "blocked")
    }


def angle_pair(d2):
    """Squared distances VS, VP, VT, SP, ST, PT. Labels P and T are measured."""
    vs, vp, vt, sp, st, pt = map(Q, d2)
    if min(vs, vp, vt, sp, st, pt) <= 0:
        raise ValueError("Six positive ranges required")
    # b points along S -> V; p and t are displacements out of V.
    bp, bt, tp = (sp - vs - vp) / 2, (st - vs - vt) / 2, (vp + vt - pt) / 2
    gp, gt = vs * vp - bp**2, vs * vt - bt**2
    opposite = bp * bt - vs * tp
    if min(gp, gt, bt, opposite) <= 0 or opposite**2 != gp * gt:
        raise ValueError(
            "Require coplanar opposite transverse tracks and forward recoil"
        )
    return bt**2 / gt, 2 * bt * bp / opposite


def fit(first, second):
    (x, y), (s, t) = first, second
    if x == s:
        raise ValueError("The two recoil angles must differ")
    slope = (t - y) / (s - x)
    intercept = y - slope * x
    mu2 = 1 + intercept * slope
    if slope <= -1 or intercept <= slope + 2 or mu2 < 0:
        raise ValueError("No physical massive-target solution on this branch")
    return intercept, slope, mu2


def squared_ranges(xp, yp, xt, yt):
    # Calibration fixtures only. Stations V=(0,0), S=(-1,0), P and T as supplied.
    return (
        1,
        xp * xp + yp * yp,
        xt * xt + yt * yt,
        (xp + 1) ** 2 + yp * yp,
        (xt + 1) ** 2 + yt * yt,
        (xp - xt) ** 2 + (yp - yt) ** 2,
    )


def control():
    # Known two-body beam, squared mass ratio 1/4. Last setting is held out.
    ranges = [
        squared_ranges(*points)
        for points in [(11, 8, 1, -1), (1, 2, 2, -1), (1, 8, 3, -1), (-1, 2, 6, -1)]
    ]
    readings = [angle_pair(row) for row in ranges]
    intercept, slope, mu2 = fit(*readings[:2])
    assert (intercept, slope, mu2) == (3, Q(-1, 4), Q(1, 4))
    assert all(y == intercept + slope * x for x, y in readings[2:])
    assert all(
        angle_pair([25 * q for q in row]) == reading
        for row, reading in zip(ranges, readings, strict=True)
    )
    # Generate an independent set of directions by Lorentz-boosting opposite
    # momenta from the centre of momentum. Target energy 5 and |p*|=3 give M=4.
    for projectile_energy in (3, 4, 5, 6, 8, 11):
        tracks = []
        for half_angle in (Q(1, 5), Q(2, 3), Q(3, 2), Q(7)):
            cosine = (1 - half_angle**2) / (1 + half_angle**2)
            sine = 2 * half_angle / (1 + half_angle**2)
            xp = Q(5, 4) * (3 * cosine + Q(3, 5) * projectile_energy)
            xt = Q(5, 4) * (3 - 3 * cosine)
            tracks.append(angle_pair(squared_ranges(xp, 3 * sine, xt, -3 * sine)))
        a, b, ratio2 = fit(*tracks[:2])
        assert ratio2 == Q(projectile_energy**2 - 9, 16)
        assert all(y == a + b * x for x, y in tracks[2:])
    # A changed third track independently contradicts that same fitted mass curve.
    x, y = angle_pair(squared_ranges(2, 8, 3, -1))
    assert y != intercept + slope * x
    # Both a noncoplanar quartet and the native 1,1,1 / 2,2,2 tripod fail the gate.
    for bad in ((1, 1, 1, 4, 4, 4), (1, 1, 1, 2, 2, 2)):
        try:
            angle_pair(bad)
        except ValueError:
            continue
        raise AssertionError("Invalid range panel passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for donor, before, after, exits in measurements():
        print(f"{donor} -> {U} at home credit {after} (was {before}), then {exits}.")
    transmitted()
    control()
    print(
        "Six directed relays. Exact two-shot mass control and held forward/backward angles pass."
    )
