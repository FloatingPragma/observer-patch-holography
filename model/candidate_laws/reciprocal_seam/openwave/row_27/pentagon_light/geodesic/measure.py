"""Angular aperture, geometric delay and first-tick ordering at the same defect."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import asin, atan2, comb, degrees, sqrt
from pathlib import Path

from ....row_26.vacuum_release.sphere import Survey
from ..atlas import charts, neighbours, require, rim
from ..detector import Detector, UNIT, SEED_HAND, MAX_BANKS
from ..measure import receipt
from .instrument import echo, hand, turn, unrelayed, vector

HERE = Path(__file__).resolve().parent
TRIGGER = 10


def calibration(det):
    """Use the published polygon and radial pulse, before this survey."""
    raw = (HERE.parent / "measurements.json").read_bytes()
    book = json.loads(raw)
    require(
        book["source"] == receipt(det.s) and book["chart_sha256"] == det.digests,
        "Changed chart",
    )
    for chart, m in zip(book["charts"], (5, 6), strict=True):
        votes = chart["polygon"]["turns"]
        require(abs(sum(v["step"] for v in votes)) == m, "Different turn")
        low, high = map(Q, chart["radial"]["counter_bounds"])
        require(
            [k for k in range(1, 7) if low <= Q(6, k) <= high] == [m],
            "Area calibration",
        )
    return dict(
        source=book["source"], charts_sha256=sha256(raw).hexdigest(), engine=det.digests
    )


def forecast(r, b):
    """Signed angles from the central pilot, ordered plus then minus."""
    require(0 < b < r / 2 and r % 2 == 0, "Two interior paths required")
    theta = degrees(atan2(sqrt(3) * b, 2 * r - b))
    d = 2 * r - b
    return dict(
        span_degrees=[round(180 - 2 * theta, 6), round(120 + 2 * theta, 6)],
        opening=[round(theta, 6), round(theta - 30, 6)],
        length_squared=[d * d, 3 * r * r],
        echo_minus_plus=round(2 * sqrt(6) * (sqrt(3) * r - d), 8),
    )


def pilot(det, origin, f):
    y = det.echo(origin, f, reply=False)[0]
    v, d2 = vector(y["at"], y["sides"])
    return dict(face=f, at=y["at"], sides=y["sides"], coeff=v, radius_squared=d2)


def routes(det, ring, r, b):
    """Determine the endpoint radii and offsets without reading the two echoes."""
    m = len(ring[1])
    origin = ring[0][0]
    a = ring[r][b]
    plus, minus = ring[r][3 * r - b], ring[r][(m - 2) * r - b]
    k = r // 2 - b
    mids = ring[b][b], ring[k][-k]
    require((plus == minus) == (m == 5), "Endpoint coincidence")
    ref = {f: pilot(det, origin, f) for f in sorted({a, plus, minus})}
    require(
        all(y["at"] == r and max(y["coeff"]) == r - b for y in ref.values()),
        "Unmatched radial marks",
    )
    predictions = forecast(ref[a]["at"], r - max(ref[a]["coeff"]))
    packets = []
    for i, (mid, target) in enumerate(zip(mids, (plus, minus), strict=True)):
        report = echo(det, a, mid, target)
        sense = turn(report["events"][2]["coeff"], ref[target]["coeff"])
        require(abs(sense - predictions["opening"][i]) < 2e-6, "Bearing discrepancy")
        require(
            abs(report["length"] ** 2 - predictions["length_squared"][i]) < 1e-7,
            "Length discrepancy",
        )
        packets.append(dict(**report, bearing=sense))
    # Both transponders stand on the straight extension of the incoming direction.
    require(
        packets[1]["events"][-1]["at"] > packets[0]["events"][-1]["at"], "Clock order"
    )
    stations = {str(f): rim(det.s, f) for f in sorted({a, *mids, plus, minus})}
    return dict(stations=stations, pilots=list(ref.values()), arms=packets)


def lifts(r, b):
    """Signed sector counts at the first difference. Return units of 9^(1-2r)."""
    a = r - b
    paths = [comb(r, j) ** 2 for j in range(a)]
    cut = sum(paths)
    through = comb(r, b) ** 2
    forward = sum(j * v for j, v in enumerate(paths))
    # Final side parallel to the direct ray. The apex adds one fifth.
    one = Q(forward, r) + Q(through * a, 5 * r)
    both = cut + Q(through, 5)
    return cut, through, [one, 0, 0, 0, 0, both - one]


def walks(s, route, n):
    """Independent weighted walk on the full sphere, including all other pentagons."""
    a, _, z = route["path"][:3]
    side = neighbours(s, z)
    coeff = route["events"][2]["coeff"]
    at = coeff.index(max(coeff))
    side = side[at:] + side[:at]
    x = {a: Q(1)}
    rows = []
    for _ in range(n):
        rows.append([x.get(h, 0) for h in side])
        y = Counter()
        for j, q in x.items():
            for h in s.dual[j]:
                y[h] += q
        x = {h: (v if s.dual.degree(h) == 6 else v * Q(6, 5)) for h, v in y.items()}
    return rows


def arrival(det, co, fl, r, b):
    """Compare a pulse with no transponder to the measured regular reference."""
    readings = []
    paths = []
    t = 2 * r
    for scheme in (co, fl):
        primary = scheme["arms"][0]
        a, _, z = primary["path"][:3]
        raw = unrelayed(det, a, z, t)
        first = next(row for row in raw if abs(row["magnetic"]) > TRIGGER)
        coeff, _ = vector(first["at"], first["sides"])
        require(first["at"] == t - b and max(coeff) == first["at"], "Direct launch")
        at = coeff.index(max(coeff))
        require(primary["events"][2]["coeff"][at] > 0, "Earliest direction")
        for row in raw:
            v = row["sides"]
            row["sides"] = v[at:] + v[:at]
        readings.append(raw)
        paths.append(walks(det.s, primary, t))
    source, reference = readings
    require(paths[0][:-1] == paths[1][:-1], "Early walk discrepancy")
    require(
        all(
            abs(x["magnetic"] - y["magnetic"]) <= 1
            and max(abs(v - w) for v, w in zip(x["sides"], y["sides"], strict=True))
            <= 1
            for x, y in zip(source[:-1], reference[:-1], strict=True)
        ),
        "Early unmarked discrepancy",
    )
    alt, through, coeff = lifts(r, b)

    def diff(u, v):
        return [x - y for x, y in zip(u, v, strict=True)]

    require(diff(paths[0][-1], paths[1][-1]) == coeff, "Unexpected walk count")
    change = diff(source[-1]["sides"], reference[-1]["sides"])
    excess = source[-1]["magnetic"] - reference[-1]["magnetic"]
    require(
        excess > TRIGGER and abs(excess - 3 * sum(coeff) * UNIT / 9**t) <= 1,
        "Late pulse",
    )
    require(
        max(
            abs(x - Q(y) * UNIT / 9 ** (t - 1))
            for x, y in zip(change, coeff, strict=True)
        )
        <= 1,
        "Aperture reading",
    )
    a, _, z = co["arms"][0]["path"][:3]
    late = turn(change, [1, 0, 0, 0, 0, 0])
    first = next(row["at"] for row in source if abs(row["magnetic"]) > TRIGGER)
    # The two nonzero bins are adjacent. The projected length is at least
    # their sum times cos(30 degrees). Each bin has error at most one.
    require(min(change) >= 0 and max(change[1:5]) == 0, "Unmodelled arrival direction")
    require(
        degrees(asin(6 / (sum(change) * sqrt(3) / 2))) < 0.01, "Weak angular reading"
    )
    # Test the complete second image separately on the regular continuation.
    u, _, v = fl["arms"][1]["path"][:3]
    plane = unrelayed(det, u, v, t)
    require(all(abs(row["magnetic"]) <= TRIGGER for row in plane[:-1]), "Early image")
    target = plane[-1]
    require(
        abs(target["magnetic"] - Q(3 * comb(t, r) * UNIT, 9**t)) <= 1,
        "Regular image weight",
    )
    side, d2 = vector(t, target["sides"])
    require(
        d2 == 3 * r * r
        and side == [2 * z for z in fl["arms"][1]["events"][2]["coeff"]],
        "Alternate image calibration",
    )
    return dict(
        first=first,
        excess_at=t,
        second_regular=target,
        regular=reference[first - 1 :],
        observed=source[first - 1 :],
        later_paths=alt,
        apex_paths=through,
        side_weights=list(map(str, coeff)),
        magnetic_change=excess,
        late_from_first=late,
        clock=hand(det, z, first, t),
    )


def run():
    s = Survey(4)
    det = Detector(s)
    cal = calibration(det)
    cone, flat = charts(s)
    results = []
    r = 6
    for b in (1, 2):
        co = routes(det, cone, r, b)
        fl = routes(det, flat, r, b)
        unmarked = arrival(det, co, fl, r, b)
        one, two = [report["clock"]["radians"] for report in co["arms"]]
        interval = [round(two[0] - one[1], 8), round(two[1] - one[0], 8)]
        require(0 < interval[0] <= 2 * b <= interval[1], "Wrong echo contrast")
        results.append(
            dict(
                r=r,
                b=b,
                cone_prediction=forecast(r, b),
                cone=co,
                flat=fl,
                direct=unmarked,
                echo_minus_plus=interval,
            )
        )
    return dict(
        calibration=cal,
        counter=UNIT,
        unrelayed_trigger=TRIGGER,
        seed=SEED_HAND,
        hand_banks=det.banks,
        bank_limit=MAX_BANKS,
        cases=results,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run()
    data = json.dumps(result, indent=1, allow_nan=False)
    if args.verify:
        require(
            json.loads(data) == json.loads((HERE / "readings.json").read_bytes()),
            "Changed readings",
        )
        print("Verified cone bearings, registered propagation and echo order.")
    else:
        print(data)
