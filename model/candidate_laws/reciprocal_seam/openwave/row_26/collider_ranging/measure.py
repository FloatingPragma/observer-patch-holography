"""Reconstruct five optical ranges and test equal-index radial trajectories."""

import argparse
from fractions import Fraction
from functools import lru_cache
import gzip
from hashlib import sha256
from itertools import combinations, product
import json
import math
from pathlib import Path
import subprocess

from ...receipts import matches
from tools.strict_json import loads

HERE = Path(__file__).resolve().parent
OBSERVATIONS = HERE / "observations.json.gz"
RECEIPT = HERE / "result.json"
PIN = "a08d3f44a9f9a5b7c048dfb73780d8423566e2f6"
CASES = [(board, v) for board, count in (("l202", 48), ("l13", 16)) for v in range(count)]
HEADS = {"l202": [1597151117, 1597151114], "l13": [11, 10]}
DRIVES = ("released", "affine", "quadratic")
SHOTS = 4 * 65_536
GUIDE = 10
SCALE = 1_000_000
AMPLIFIER_HALF_STEP = 2 ** -23


def require(condition, message):
    if not condition:
        raise ValueError(message)


def interval_product(a, b):
    values = [x*y for x in a for y in b]
    return min(values), max(values)


def divide(a, b):
    require(b[0] > 0, "Unresolved gain or first radial signal")
    return interval_product(a, (1/b[1], 1/b[0]))


def signed_mean(blocks):
    require(len(blocks) == 4 and all(type(n) is int and 0 <= n <= 65_536 for n in blocks),
            "Incomplete four-block pointer reading")
    return 2 * sum(blocks)/SHOTS - 1


def signals(lamps, counts, family, quantized):
    error = math.sqrt(2 * math.log(2 * family/.01) / SHOTS)
    if quantized:
        # Rounding the binary pointer threshold to a 53-bit draw moves a signed mean by at most 2^-53.
        error += 2 ** -53
    require(len(lamps) == len(counts) == 5, "Missing radial channel")
    result = []
    for (minus, plus), record in zip(lamps, counts, strict=True):
        minus, plus = signed_mean(minus), signed_mean(plus)
        gain, bias = (plus-minus)/1.44, (plus+minus)/2
        y = signed_mean(record)-bias
        lo, hi = divide((y-2*error, y+2*error), (gain-error/.72, gain+error/.72))
        slack = AMPLIFIER_HALF_STEP if quantized else 0
        result.append((y/gain, (lo-slack, hi+slack)))
    return result


def near_range(s):
    r1, r3 = s[0], s[2]
    def decode(ratio):
        cosine = math.sqrt(min(4, max(0, 1 + ratio))) / 2
        return GUIDE * math.acos(cosine) / math.pi
    ratio = divide(r3[1], r1[1])
    require(ratio[0] <= 3 and ratio[1] >= -1, "Odd harmonics exclude every complementary range")
    return decode(r3[0]/r1[0]), decode(ratio[1]), decode(ratio[0])


def integer_bounds(bounds):
    return math.floor(bounds[0]*SCALE), math.ceil(bounds[1]*SCALE)


def reflected(bounds):
    return GUIDE*SCALE - bounds[1], GUIDE*SCALE - bounds[0]


def labels(near):
    # A global exchange of the two names reflects every trajectory through L/2.
    for side in product((False, True), repeat=4):
        yield [reflected(box) if far else box for box, far in zip(near, (False, *side), strict=True)]


@lru_cache(maxsize=3)
def circuits(degree):
    tests = []
    for points in combinations(range(5), degree+2):
        denominators = [math.prod(k-j for j in points if j != k) for k in points]
        multiple = math.lcm(*denominators)
        tests.append((points, [multiple // d for d in denominators]))
    return tests


def linear_bounds(boxes, weights):
    lo = hi = 0
    for (a, b), w in zip(boxes, weights, strict=True):
        lo += w * (a if w > 0 else b)
        hi += w * (b if w > 0 else a)
    return lo, hi


def relaxation(boxes, degree):
    """Least equal enlargement of every interval admitting a polynomial; units are microranges."""
    needed = Fraction(0)
    for points, weights in circuits(degree):
        lo, hi = linear_bounds([boxes[k] for k in points], weights)
        needed = max(needed, Fraction(max(0, lo, -hi), sum(map(abs, weights))))
    return needed


def fifth_ratio(box):
    """Range of sin(5 theta)/sin(theta) on a (possibly reflected) radial interval."""
    left, right = max(0, box[0]/SCALE), min(GUIDE, box[1]/SCALE)
    if left > right:
        return None
    turning = GUIDE * math.acos(math.sqrt(3/8)) / math.pi
    u = [left, right, *(x for x in (turning, GUIDE/2, GUIDE-turning) if left < x < right)]
    z = [4*math.cos(math.pi*r/GUIDE)**2 for r in u]
    values = [x*x-3*x+1 for x in z]
    return min(values)-1e-12, max(values)+1e-12


def agrees(first, second):
    return first[0] <= second[1] and second[0] <= first[1]


def held_fifth(near, readings):
    # Fit the quadratic only at epochs 0, 2 and 4. At 1 and 3 use R1 for
    # brightness normalization and R5 as the held measurement. R3 stays hidden.
    candidates = 0
    for mid, end in product((False, True), repeat=2):
        anchors = [near[0], reflected(near[2]) if mid else near[2], reflected(near[4]) if end else near[4]]
        for epoch, weights in ((1, (3, 6, -1)), (3, (-1, 6, 3))):
            box = linear_bounds(anchors, weights)
            predicted = fifth_ratio((box[0]/8, box[1]/8))
            r1, r5 = readings[epoch][0][1], readings[epoch][4][1]
            if predicted is None or not agrees(interval_product(r1, predicted), r5):
                break
        else:
            candidates += 1
    return candidates


def compare_case(case):
    boxes, readings = [], []
    for k, frame in enumerate(case["frames"]):
        require(type(frame["epoch"]) is int and frame["epoch"] == k, "Acquisitions out of order")
        # Reproduce the released fit, then enlarge the uncertainty for all
        # 3 x 64 configurations and allow the finite amplifier rounding.
        original = near_range(signals(case["lamp"], frame["counts"], 270, False))
        value, lo, hi = original
        far = [GUIDE-value, GUIDE-hi, GUIDE-lo]
        require(all(math.isclose(a, b, rel_tol=0, abs_tol=1e-12)
                    for a, b in zip((*original, *far), (*frame["near"], *frame["far"]), strict=True)),
                "Local reconstruction differs from collider's range reader")
        s = signals(case["lamp"], frame["counts"], len(DRIVES)*len(CASES)*35, True)
        near = integer_bounds(near_range(s)[1:])
        require(0 <= near[0] <= near[1] <= GUIDE*SCALE//2, "Invalid near shell")
        require(all(s[i][1][0] <= 0 <= s[i][1][1] for i in (1, 3)), "Even harmonic control fails")
        require(agrees(interval_product(s[0][1], fifth_ratio(near)), s[4][1]),
                "Within-epoch fifth harmonic rejects the range family")
        boxes.append(near)
        readings.append(s)
    require(len(boxes) == 5, "Missing acquisition")
    outcome = {}
    for d in (1, 2, 3):
        gaps = [relaxation(track, d) for track in labels(boxes)]
        outcome[d] = (sum(x == 0 for x in gaps), min(gaps))
    return outcome, held_fifth(boxes, readings), boxes


def named_track(case, drive, boxes):
    """Compare every station's commissioned range to its command and measured shell."""
    variant = math.sin(case["variant"])
    track = []
    for k, (frame, near_box) in enumerate(zip(case["frames"], boxes, strict=True)):
        t = k - 2
        if drive == "affine":
            first_range = GUIDE/2 + t*(1.36 + .02*variant)
        elif drive == "quadratic":
            first_range = GUIDE/2 - t*t*(.68 + .01*variant)
        else:
            near = (2.25, 2.85, 5, 2.85, 2.25)[k] + (.04*variant if t else 0)
            first_range = near if t <= 0 else GUIDE-near
        arms = frame["inputRanges"]
        require(len(arms) == 2 and all(len(arm) == 2 for arm in arms), "Missing named source ranges")
        for arm, ranges in enumerate(arms):
            for station, actual in enumerate(ranges):
                expected = first_range if station == arm else GUIDE-first_range
                require(type(actual) in (float, int) and 0 <= actual <= GUIDE
                        and math.isclose(actual, expected, rel_tol=0, abs_tol=1e-12),
                        "A named source head differs from its commissioned range")
                lo, hi = near_box if expected <= GUIDE/2 else reflected(near_box)
                require(lo <= actual*SCALE <= hi, "Commanded witness outside the measured interval")
        track.append(float(arms[0][0]))
    return track


def retiming(r, last_arrival):
    """Change only the launch times of the measured first head in the original arm."""
    require(all(b > a for a,b in zip(r, r[1:])), "No increasing passage")
    def clock(power):
        return [1000 * (v**power-r[0]**power) / (r[-1]**power-r[0]**power) for v in r]
    free, attractive = clock(1), clock(1.5)
    gap = min(b-a for times in (free, attractive) for a,b in zip(times, times[1:]))
    require(gap > last_arrival, "Witness acquisitions overlap")
    return {"r": r, "free": free, "attractive": attractive, "shortest_wait_between_launches": gap}


def read(data):
    require(data["pin"] == PIN and data["blocks"] == 4 and data["shots_per_block"] == 65536,
            "Different collider release or pointer")
    require(set(data["trials"]) == set(DRIVES), "Missing registered range drives")
    require(set(data["relabeling"]) == {f"{board}-{v}" for board, v in CASES}
            and all(len(bytes.fromhex(digest)) == 32 for digest in data["relabeling"].values()),
            "Incomplete comparison under exchanging the heads' optical inputs")
    require(data["routeBooks"].keys() == HEADS.keys(), "Different source boards")
    for board, book in data["routeBooks"].items():
        require(book["launch"] == HEADS[board], "Different ordered native source stations")
        rows = book["rows"]
        require(len(rows) == len({row["id"] for row in rows}) == 14
                and max(row["arrival"] for row in rows) == book["end"]
                and all(row["trigger"] == book["trigger"] and row["arrival"] == book["trigger"] + len(row["relay"])
                        for row in rows), "Different local acquisition clock")
    output = {}
    for drive in DRIVES:
        cases = data["trials"][drive]
        require([(v["board"], v["variant"]) for v in cases] == CASES, "Incomplete ordered campaign")
        gaps = {d: [] for d in (1, 2, 3)}
        counts = {d: [] for d in gaps}
        held = []
        waits = []
        for i, case in enumerate(cases):
            require(case["lamp"] == data["trials"]["released"][i]["lamp"], "Changed calibration")
            outcomes, fifth, boxes = compare_case(case)
            named = named_track(case, drive, boxes)
            for d, (count, gap) in outcomes.items():
                gaps[d].append(gap)
                counts[d].append(count)
            held.append(fifth)
            if drive == "released":
                witness = retiming(named, data["routeBooks"][case["board"]]["end"])
                waits.append(witness["shortest_wait_between_launches"])
                if i == 0:
                    example = {k: [round(x, 6) for x in witness[k]] for k in ("r", "free", "attractive")}
        output[drive] = {
            "configurations": len(cases),
            "equal_index_polynomials": {str(d): {
                "configurations_admitting_a_labeling": sum(v > 0 for v in counts[d]),
                "admissible_labelings": sum(counts[d]), "tested_labelings": 16 * len(cases),
                "smallest_extra_guide_radius_across_configurations": str(min(gaps[d])/SCALE),
                "largest_extra_guide_radius_across_configurations": str(max(gaps[d])/SCALE),
            } for d in gaps},
            "held_fifth_excludes_all_quadratics": held.count(0),
            "held_fifth_surviving_anchor_labelings": sum(held),
        }
        if drive == "released":
            output[drive]["two_clock_example_l202_variant_0"] = example
            output[drive]["shortest_witness_launch_gap_rounded_down"] = math.floor(min(waits))
    return output


def same_acquisition(saved, replayed, *, range_value=False):
    """Keep pointers and routes exact. Allow libm rounding only in optical range fields."""
    if range_value and type(saved) in (float, int) and type(replayed) in (float, int):
        return math.isclose(saved, replayed, abs_tol=1e-12, rel_tol=0)
    if type(saved) is not type(replayed):
        return False
    if isinstance(saved, dict):
        return saved.keys() == replayed.keys() and all(
            same_acquisition(value, replayed[key], range_value=key in {"near", "far", "inputRanges"})
            for key, value in saved.items())
    if isinstance(saved, list):
        return len(saved) == len(replayed) and all(
            same_acquisition(a, b, range_value=range_value) for a, b in zip(saved, replayed, strict=True))
    return saved == replayed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collider", type=Path, help="reacquire from the pinned Collider checkout with Node")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--deposit", action="store_true", help="write the computed summary")
    mode.add_argument("--verify", action="store_true", help="verify the typed measurement receipt (default)")
    args = parser.parse_args()
    raw = gzip.decompress(OBSERVATIONS.read_bytes())
    data = loads(raw.decode("utf-8"))
    if args.collider:
        native = subprocess.check_output(["node", str(HERE / "acquire.mjs"), str(args.collider.resolve())])
        require(same_acquisition(data, loads(native.decode("utf-8"))), "Different native pointer observations")
    result = {"observations_sha256": sha256(raw.rstrip(b"\r\n")).hexdigest(), "pin": PIN, "drives": read(data)}
    if args.deposit:
        RECEIPT.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    else:
        require(matches(RECEIPT, result), "Different radial trajectory receipt")
    print("Verified 64 five-epoch configurations on each of three range drives")


if __name__ == "__main__":
    main()
