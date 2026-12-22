"""A reviewer reconstruction of OW-04/05 using independent quaternion and skew-form calculations."""

import argparse
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from math import comb, cos, expm1, isclose, log, pi, sin, sqrt
from pathlib import Path


def digest(folder):
    items = (
        p
        for p in sorted(folder.rglob("*"))
        if p.is_file()
        and not any(
            v.startswith(".") or v == "__pycache__" for v in p.relative_to(folder).parts
        )
    )
    return sha256(
        "".join(
            f"{sha256(p.read_bytes()).hexdigest()}  {p.relative_to(folder).as_posix()}\n"
            for p in items
        ).encode()
    ).hexdigest()


def packed(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def cross(a, b):
    return tuple(
        a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3]
        for i in range(3)
    )


def turn(a, b, steps):
    # Exponentiate the law as a quaternion; the relative scalar is their R4 inner product.
    v = [
        -pi / 20 * (sqrt(2) * (x + y) + z)
        for x, y, z in zip(a, b, cross(a, b), strict=True)
    ]
    norm = sqrt(dot(v, v))
    return [cos(steps * norm / 2), *(x * sin(steps * norm / 2) / norm for x in v)]


def applied(q, u):
    c, *a = q
    au = dot(a, u)
    return [
        (2 * c * c - 1) * x + 2 * au * v + 2 * c * w
        for x, v, w in zip(u, a, cross(a, u), strict=True)
    ]


def joined_votes(vote, must_stay):
    total = sum(sum(row) for row in vote)
    homes = sum(row[j] for j, row in enumerate(vote))
    marked = sum(sum(row[:12]) for row in vote)
    if must_stay:
        assert homes == marked, (
            "native optical destination differs from original address"
        )
    return [
        total,
        marked,
        homes,
        sum(row[12] for row in vote),
        sum(row[13] for row in vote),
    ]


def optics(root):
    data = packed(root / "records.json.gz")
    coords = data["coordinates"]
    phi = (1 + sqrt(5)) / 2
    conjugate = [
        [x if abs(abs(x) - phi) > 1e-10 else (-1 if x > 0 else 1) / phi for x in xyz]
        for xyz in coords
    ]
    geometric_edges = {
        (a, b)
        for a in range(12)
        for b in range(12)
        if abs(sum((x - y) ** 2 for x, y in zip(coords[a], coords[b], strict=True)) - 4)
        < 1e-8
    }
    assert len(geometric_edges) == 60 and geometric_edges == set(
        map(tuple, data["edges"])
    )
    lows = []
    twos = []
    summary = []
    for (a, b), s in zip(data["edges"], data["spectra"], strict=True):
        for n in (2, 3):
            q = turn(coords[a], coords[b], n)
            t = turn(conjugate[a], conjugate[b], n)
            c = 2 * dot(q, t) ** 2 - 1
            assert abs(c - s["cosines"][n - 1]) < 5e-10
            (twos if n == 2 else lows).append(c)
        xi, eta = applied(q, s["initial"]), applied(t, s["initial"])
        assert abs(dot(xi, eta)) < 2e-9 and abs(abs(dot(s["analyzer"], eta)) - 1) < 2e-9
    assert max(twos) > 0 and max(lows) < 0
    for rep, lab in enumerate(data["labs"]):
        cal = data["calibration_shots"]
        assert len(lab["calibration"]) == 60
        for c in lab["calibration"]:
            assert c["native"] == [0, cal] and c["equalized_reader"] == [0, 0]
        stats = lab["stops"]["150"]
        n_one = sum(stats["all_original_words"][1 << i] for i in range(12))
        arms = stats["arms"]
        out = {
            a: joined_votes(t["single_observer_verdict"], a == "native")
            for a, t in arms.items()
        }
        assert all(
            v[0] == n_one and sum(v[j] for j in (1, 3, 4)) == n_one
            for v in out.values()
        )
        for name, v in out.items():
            marked_physical = sum(
                sum(row[:12]) for row in arms[name]["single_before_after"]
            )
            if name == "sector_loss":
                assert marked_physical == 0 and v[1] == 0
            elif name == "equalized_reader":
                assert marked_physical == n_one and v[1] == 0
            else:
                assert marked_physical == n_one and v[1] + v[4] == n_one
        assert sum(stats["all_original_words"]) == 2**17
        if rep == 0:
            falsified = [
                row.copy() for row in arms["native"]["single_observer_verdict"]
            ]
            falsified[0][0] -= 1
            falsified[0][1] += 1
            try:
                joined_votes(falsified, True)
            except AssertionError:
                pass
            else:
                raise AssertionError("accepted a mislocated native token")
        summary.append(out)
    p_single_panel = 1 - sum(comb(16, x) for x in range(3)) / 2**16
    epsilon = -expm1(log(0.01 / (2 * 60 * 2)) / data["calibration_shots"])
    joint_bound = (1 - 24 * epsilon) * p_single_panel**12
    assert isclose(joint_bound, 0.9607976538087242, abs_tol=5e-12)
    assert [sum(lab["native"][j] for lab in summary) for j in (0, 1, 4)] == [
        749,
        735,
        14,
    ]
    assert (
        sum(lab["quarter_exchange"][1] - lab["quarter_exchange"][2] for lab in summary)
        == 676
    )
    return {
        "min_cosine": min(lows),
        "max_cosine": max(lows),
        "completion": p_single_panel**12,
        "error_bound": epsilon,
        "correct_complete_lower": joint_bound,
        "at_150": summary,
    }


def distinguishability(sequence):
    # Difference between conjugate rank-one starts is i times a rank-two real skew form / sqrt(3).
    # Each common plus compresses it by M L M^T. On a first minus the two conditional densities coincide.
    skew = [[Fraction(0) for _ in range(4)] for _ in range(4)]
    for a, b in [(0, 1), (1, 2), (2, 0)]:
        skew[a][b] = Fraction(1)
        skew[b][a] = Fraction(-1)

    def d2():
        return sum(skew[i][j] ** 2 for j in range(4) for i in range(j)) / 3

    out = [d2()]
    for a, b in sequence:
        merged = [(x + y) / 2 for x, y in zip(skew[a], skew[b], strict=True)]
        skew[a] = merged.copy()
        skew[b] = merged.copy()
        for row in skew:
            row[a] = row[b] = (row[a] + row[b]) / 2
        out.append(d2())
    return out


def field_totals(hist):
    # One refusal, then 3 prepared hands × 4 posted words × (hit,miss) × 3 spin bins.
    assert len(hist) == 73 and sum(hist) == 2**29
    results = []
    for hand in (1, 2):
        triples = [
            hist[1 + hand * 24 + i * 6 : 1 + hand * 24 + i * 6 + 3] for i in range(4)
        ]
        neg, zero, pos = map(sum, zip(*triples, strict=True))
        admitted = sum(hist[1 + hand * 24 : 1 + (hand + 1) * 24])
        n = neg + zero + pos
        signed = pos - neg
        results.append(
            (
                Fraction(n, admitted),
                Fraction(signed, admitted),
                Fraction(signed, n),
                admitted,
                n,
            )
        )
    values = [float(results[0][i] - results[1][i]) for i in range(3)]
    radii = [
        sum(sqrt(2 * log(2 * 4096 / 0.01) / v[j]) for v in results) for j in (3, 4)
    ]
    return values, radii


def field(root):
    b = packed(root / "crossed-counts.json.gz")
    law = json.loads((root / "crossed.json").read_bytes())
    target = law["entries"]["boundary/2"]["verifiers"]["1"]["law"]["per_hand"]
    assert isclose(target[0]["joint"], target[1]["joint"], abs_tol=1e-10)
    # In the only word retaining the hand, the fixed return amplitudes are
    # 2/3 + conjugate(omega)/12 and conjugate(omega)/4. Its successful return
    # leaves axial material at the probe, which has exactly zero signed spin.
    bright, dark = (Fraction(2, 3), Fraction(1, 12)), (Fraction(0), Fraction(1, 4))
    power = [a * a - a * b + b * b for a, b in (bright, dark)]
    assert power == [Fraction(19, 48), Fraction(1, 16)]
    assert power[0] - power[1] == Fraction(1, 3)
    assert (
        abs((target[0]["selected"] - power[0]) - (target[1]["selected"] - power[1]))
        < 2e-10
    )
    predicted = target[0]["joint"] * (
        1 / target[0]["selected"] - 1 / target[1]["selected"]
    )
    assert abs(predicted - 0.0047603136) < 1e-9
    exact = distinguishability([(0, 3), (2, 3), (0, 1)])
    assert exact == [1, Fraction(2, 3), Fraction(1, 6), 0]
    assert distinguishability([(0, 1)]) == [1, 0]
    result = []
    for rep in range(2):
        raw = b[f"precision/boundary/2/verifier1/{rep}"]
        diff, radius = field_totals(raw)
        assert abs(diff[0] - 1 / 3) < radius[0] and abs(diff[1]) < radius[0]
        assert abs(diff[2] - predicted) < radius[1] and diff[2] > radius[1]
        for control in ("erased", "parked"):
            d, r = field_totals(b[f"precision/{control}/2/verifier1/{rep}"])
            assert abs(d[2]) < r[1]
        # Reverse the two spin outcomes within each successful-return bin, preserving all per-hand
        # counts, all word frequencies and all postselection denominators.
        altered = raw.copy()
        for hand in (1, 2):
            for word in range(4):
                start = 1 + hand * 24 + word * 6
                altered[start], altered[start + 2] = altered[start + 2], altered[start]
        assert sum(altered) == sum(raw)
        flipped, rad = field_totals(altered)
        assert flipped[0] == diff[0] and abs(flipped[2] - predicted) > rad[1]
        result.append((diff, radius))
    return {
        "crossed_counts": result,
        "predicted_conditional": predicted,
        "D_squared": list(map(str, exact)),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--study-root", type=Path, default=Path(__file__).resolve().parents[2]
    )
    root = parser.parse_args().study_root
    for name, fn in (
        ("row_04/orbital_line", optics),
        ("row_05/stationary_current", field),
    ):
        folder = root / name
        print(name, digest(folder), json.dumps(fn(folder), sort_keys=True))
