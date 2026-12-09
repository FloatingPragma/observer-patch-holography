"""Test the variable-curvature optical interpretation against six observers' local echo tickets."""

import argparse
import json
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, permutations, product
from math import factorial
from pathlib import Path

HERE = Path(__file__).resolve().parent
PIN = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
OWNERS = ("52", "248", "43", "40", "203", "55")
ANCHORS = ("248", "43", "40", "55")


def read_ranges(receipt):
    """Difference the sender's two home dates, never the two observers' clocks."""
    if (receipt["release"], receipt["run"], receipt["manifest_sha256"]) != (
        "20261203-electric-seams-v1", "level202-r7904", PIN
    ):
        raise ValueError("Wrong aperture")
    dates = {}
    ranges = {}
    for trial in receipt["trials"]:
        row = dict(zip(receipt["trial_columns"], trial, strict=True))
        arm, sender, receiver, shift = (row[k] for k in ("opening", "sender", "receiver", "local_delay"))
        key = arm, sender, receiver, shift
        if key in dates or not Q(row["first_received_thirds"]):
            raise ValueError("Duplicate or unmarked trial")
        dates[key] = row["send_mark"], row["return_mark"]
        pair = sender, receiver
        distance = Q(row["return_mark"] - row["send_mark"], 2)
        if distance <= 0 or ranges.setdefault(pair, distance) != distance:
            raise ValueError("The two openings or launch times give different ranges")
    expected = {(arm, a, b, shift) for arm, (a, b), shift in product(
        ("original", "exchanged"), permutations(OWNERS, 2), (0, 3))}
    if dates.keys() != expected:
        raise ValueError("Missing enrolled trial")
    faces = {owner: receipt["face_indices_and_oriented_taps"][owner][0] for owner in OWNERS}
    for a, b in permutations(OWNERS, 2):
        if ranges[a, b] != ranges[b, a] or ranges[a, b] != 1 + abs(faces[a] - faces[b]):
            raise ValueError("Clock ranges disagree with the face latency control")
    if sorted(faces.values()) != [0, 0, 1, 1, 2, 2]:
        raise ValueError("The three face pairs have changed")
    closed = receipt["middle_face_closed_203_to_55"]
    if closed["reception"] is not None or closed["return_mark"] is not None:
        raise ValueError("Closed middle face unexpectedly passed the tag")
    return ranges | {(a, a): Q(0) for a in OWNERS}


def det(matrix):
    if not matrix:
        return 1
    return sum((-1)**j * x * det([r[:j] + r[j+1:] for r in matrix[1:]])
               for j, x in enumerate(matrix[0]))


def lower_eigenvalue(ranges):
    gram = [[(ranges["52", a]**2 + ranges["52", b]**2 - ranges[a, b]**2) / 2
             for b in ANCHORS] for a in ANCHORS]
    # All principal minors nonnegative certifies positive semidefiniteness.
    shifted = [[x - (Q(1, 2) if i == j else 0) for j, x in enumerate(row)]
               for i, row in enumerate(gram)]
    for size in range(1, 5):
        for cols in combinations(range(4), size):
            if det([[shifted[i][j] for j in cols] for i in cols]) < 0:
                raise ValueError("Fourth eigenvalue below 1/2")
    if det(shifted) != 0:
        raise ValueError("Fourth eigenvalue above 1/2")
    return Q(1, 2)


def flat_replay(ranges, subtracted):
    """Find the minimum Euclidean dimension for this common latency at exact precision."""
    others = OWNERS[1:]
    def squared(a, b):
        return (ranges[a, b] - subtracted)**2 if a != b else Q(0)
    gram = [[(squared("52", a) + squared("52", b) - squared(a, b)) / 2
             for b in others] for a in others]
    rank = 0
    for size in range(1, len(others) + 1):
        for indices in combinations(range(len(others)), size):
            minor = det([[gram[i][j] for j in indices] for i in indices])
            if minor < 0:
                raise ValueError("Corrected ranges lack a flat realization")
            if minor > 0:
                rank = size
    return rank


def trig(x, parity, stop):
    # Alternating next term on 0 <= x <= 1. Even stop bounds from above.
    return sum((-1)**k * x**(2*k+parity) / factorial(2*k+parity) for k in range(stop+1))


def sinh_upper(x):
    terms = sum(x**(2*k+1) / factorial(2*k+1) for k in range(6))
    return terms + x**13 / factorial(13) / (1 - x*x / (14*15))


def hinge(a, b, radius):
    # The curvature envelope is 1/radius²; the CQG hinge theorem uses its square root.
    x, y = a/radius, b/radius
    t = x+y
    if not 0 < x <= Q(1, 2) or not 0 < y <= Q(1, 2):
        raise ValueError("Station exceeds the half-ball radius")
    nu_upper = (trig(t, 1, 4) - t*trig(t, 0, 5)) / trig(t, 1, 5)**3
    positive = nu_upper * trig(x, 1, 4)**2 * trig(y, 1, 4)**2 / 2
    negative = sinh_upper(x)**2 * sinh_upper(y)**2 / 6
    return radius**2 * max(positive, negative)


def ceiling_micro(x):
    return -(-x.numerator * 10**6 // x.denominator) / 10**6


def certificate(ranges, tolerance):
    radius = 2*(max(ranges["52", a] for a in ANCHORS) + tolerance)
    def sq_error(a, b):
        return tolerance*(2*ranges[a, b] + tolerance)
    rows = []
    for a in ANCHORS:
        read_error = sq_error("52", a)
        curvature = 0
        for b in ANCHORS:
            if a != b:
                read_error += (sq_error("52", a) + sq_error("52", b) + sq_error(a, b))/2
                curvature += hinge(ranges["52", a] + tolerance, ranges["52", b] + tolerance, radius)
        rows.append((read_error, curvature))
    # The two symmetric matrix errors have jointly bounded absolute row sums.
    band = max(clock + curvature for clock, curvature in rows)
    if band >= lower_eigenvalue(ranges):
        raise ValueError("Inputs do not give a three-dimensional exclusion")
    return dict(half_range_error=str(tolerance), normal_ball_radius=str(radius),
                absolute_sectional_curvature_at_most=str(1/radius**2),
                clock_row_sum_up=ceiling_micro(max(item[0] for item in rows)),
                curvature_row_sum_up=ceiling_micro(max(item[1] for item in rows)),
                joint_row_sum_up=ceiling_micro(band), observed_fourth_eigenvalue="1/2")


def run():
    raw = (HERE / "records.json").read_bytes()
    ranges = read_ranges(json.loads(raw))
    return dict(source_sha256=sha256(raw).hexdigest(), manifest_sha256=PIN, station="52",
                comparison_stations=ANCHORS, local_clock_trials=120,
                flat_minimum_dimension_by_common_subtraction={
                    str(b): flat_replay(ranges, b) for b in (Q(0), Q(1, 2), Q(65535, 65536), Q(1))},
                bounds=[certificate(ranges, error) for error in (Q(0), Q(1, 1024))])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    dest = HERE / "optical-range-bound.json"
    result = json.dumps(run(), indent=2) + "\n"
    if cli.parse_args().write:
        dest.write_text(result)
    elif result != dest.read_text():
        raise SystemExit("Optical range bounds differ from the receipt")
    else:
        print(result, end="")
