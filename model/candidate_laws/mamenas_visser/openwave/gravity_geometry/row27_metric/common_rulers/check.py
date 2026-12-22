"""Bounded independent reduction of public diamond words and qutrit detector counts."""

import argparse
from fractions import Fraction
import gzip
import hashlib
import json
import math
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from fringes import reduce_fringe  # noqa: E402

IDENTITY = [[float(i == j) for j in range(3)] for i in range(3)]
PAIRS = ((0, 1), (0, 2), (1, 1), (1, 2))
SOURCES = {
    "low": [29 / 72, 19 / 72, 19 / 72, 5 / 72],
    "high": [35 / 72, 13 / 72, 13 / 72, 11 / 72],
    **{f"p{k}": [int(k == j) for j in range(4)] for k in range(4)},
}
LIMIT = 100000


def need(ok, message):
    if not ok:
        raise ValueError(message)


def delta(n):
    return math.sqrt(math.log(2 * LIMIT / 0.005) / (2 * n))


def dot(a, b):
    return sum(x.conjugate() * y for x, y in zip(a, b))


def cross(a, b):
    return [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]


def mv(m, x):
    return [sum(a * b for a, b in zip(row, x)) for row in m]


def mm(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def norm(a):
    return math.sqrt(dot(a, a).real)


def rotation(u, v):
    w = [
        -math.pi / 5 * (math.sqrt(2) * (x + y) / 4 + z / 4)
        for x, y, z in zip(u, v, cross(u, v))
    ]
    angle = norm(w)
    axis = [t / angle for t in w]
    columns = []
    for unit in IDENTITY:
        columns.append(
            [
                math.cos(angle) * k
                + math.sin(angle) * p
                + (1 - math.cos(angle)) * dot(axis, unit) * j
                for k, p, j in zip(unit, cross(axis, unit), axis)
            ]
        )
    return [list(row) for row in zip(*columns)], angle, axis


def ingredients(data):
    geometry = data["geometry"]
    need(
        geometry["design_sha256"]
        == hashlib.sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
        "protocol",
    )
    seams = {tuple(e) for e in geometry["seams"]}
    vectors = geometry["vectors"]
    phi = (1 + math.sqrt(5)) / 2
    conjugate = (1 - math.sqrt(5)) / 2
    need(geometry["ports"] == [0, 1, 5, 11], "prepared ports changed")
    for val, v in zip((phi, conjugate), vectors, strict=True):
        coords = set()
        for a in (-1, 1):
            for b in (-val, val):
                coords.update(((0, a, b), (a, b, 0), (b, 0, a)))
        need({tuple(x) for x in v} == coords, "icosahedral coordinate construction")
        inferred = {
            (a, b)
            for a in range(12)
            for b in range(a + 1, 12)
            if abs(sum((x - y) ** 2 for x, y in zip(v[a], v[b])) - 4) < 1e-12
        }
        need(inferred == seams and len(seams) == 30, "independent chord incidence")
    for first, second in zip(*vectors):
        for x, y in zip(first, second):
            expected = conjugate * (1 if x > 0 else -1) if abs(x) == phi else x
            need(y == expected, "portwise Galois conjugation")

    def common(a, b):
        return {
            i
            for i in range(12)
            if tuple(sorted((a, i))) in seams and tuple(sorted((b, i))) in seams
        }

    need(
        common(0, 5) == {1, 11} and common(1, 11) == {0, 5} and (1, 11) not in seams,
        "two independent routes",
    )
    matrices = {}
    phases = {}
    lines = []
    for s, coords in enumerate(vectors):
        for a, b in sorted(
            set((a, b) for row in data["routes"].values() for a, b in row) | {(0, 5)}
        ):
            m, ang, axis = rotation(coords[a], coords[b])
            matrices[(a, b, s)] = m
            phases[(a, b, s)] = ang
            saved = geometry["rotations"][f"{a}-{b}-{s}"]
            need(
                max(abs(x - y) for row, old in zip(m, saved) for x, y in zip(row, old))
                < 2e-13,
                "native Rodrigues calibration",
            )
            if (a, b) == (0, 5):
                x = cross(axis, IDENTITY[min(range(3), key=lambda i: abs(axis[i]))])
                x = [z / norm(x) for z in x]
                h = [(v - 1j * w) / math.sqrt(2) for v, w in zip(x, cross(axis, x))]
                source_lines = [h, axis, [y.conjugate() for y in h]]
                archive = [[complex(*k) for k in line] for line in geometry["lines"][s]]
                need(
                    all(
                        abs(abs(dot(u, v)) - 1) < 1e-12
                        for u, v in zip(source_lines, archive)
                    ),
                    "native source lines",
                )
                lines.append(source_lines)
    for a, b in seams:
        first = rotation(vectors[0][a], vectors[0][b])[1]
        second = rotation(vectors[1][a], vectors[1][b])[1]
        need(abs(first / second - phi**2) < 1e-13, "native clock frequency ratio")
    return matrices, phases, lines


def material(edge, s, kernel, m):
    if kernel == "still":
        return IDENTITY
    a, b = (0, 11) if kernel == "aligned" and 11 in edge else edge
    return m[(a, b, s)]


def model(route, kernel, s, launch, case, gates, lines):
    left_label, h = PAIRS[case]
    ports = {0: lines[0][left_label], 1: lines[0][1], 5: lines[0][h], 11: lines[s][1]}
    sec = {0: 0, 1: launch, 5: 0, 11: s}
    masses = []
    for w in range(2 ** len(route)):
        v = ports.copy()
        prob = 1.0
        for i, edge in enumerate(route):
            a, b = edge
            chance = (
                0.5
                if sec[a] != sec[b]
                else max(0, min(0.5, (1 - abs(dot(v[a], v[b])) ** 2) / 2))
            )
            if w >> i & 1:
                prob *= chance
                for p in (a, b):
                    v[p] = mv(material(edge, sec[p], kernel, gates), v[p])
            else:
                prob *= 1 - chance
        masses.append(prob)
    return masses


def population(data, matrices, lines):
    largest = [0.0, 0.0]
    expected = {}
    slots = {}
    for route, edges in data["routes"].items():
        incoming = [i for i, e in enumerate(edges) if 11 in e]
        for kernel in ("aligned", "native", "still"):
            for s in (0, 1):
                for launch in (0, 1):
                    pure = [
                        model(edges, kernel, s, launch, j, matrices, lines)
                        for j in range(4)
                    ]
                    for src, weights in SOURCES.items():
                        key = f"{route}-{kernel}-{s}-{launch}-{src}"
                        predicted = [
                            sum(a * b for a, b in zip(weights, col))
                            for col in zip(*pure)
                        ]
                        expected[key] = predicted
                        tables = data["words"][key]
                        for i, (which, size) in enumerate(
                            (
                                ("grouped", data["word_starts"]),
                                ("direct", data["direct_starts"]),
                            )
                        ):
                            hits = tables[which]
                            need(sum(hits) == size, "word census")
                            gap = max(
                                abs(k / size - p) for k, p in zip(hits, predicted)
                            )
                            largest[i] = max(largest[i], gap)
                            need(
                                gap < delta(size),
                                "finite-word law differs from observations",
                            )
                        hits = tables["grouped"]
                        n = sum(hits)
                        slots[key] = {
                            str(edge[0]): sum(
                                c for w, c in enumerate(hits) if w >> j & 1
                            )
                            / n
                            for j, edge in enumerate(edges)
                            if j in incoming
                        }
                        slots[key]["cdf"] = [
                            sum(
                                c
                                for w, c in enumerate(hits)
                                if any(w >> j & 1 for j in incoming[:k])
                            )
                            / n
                            for k in range(1, len(incoming) + 1)
                        ]
    return largest, expected, slots


def spin_calibration(data, phases):
    out = {}
    maps = {}
    for key, rows in data["spin"].items():
        arm, port, sector = key.split("-")
        s = int(sector)
        p = int(port)
        measured = [[0.0] * 3 for _ in range(3)]
        lo = hi = 0.0
        for x, row in enumerate(rows):
            for y, counts in enumerate(row):
                n = sum(counts[3:])
                total = sum(counts)
                need(
                    total == data["tomography_starts"]
                    and abs(n / total - 0.5) <= delta(total),
                    "calibration reference signs",
                )
                mean = (counts[5] - counts[3]) / n
                measured[y][x] = mean
                if x == y:
                    lo += mean - 2 * delta(n)
                    hi += mean + 2 * delta(n)

        def inv(z):
            return math.acos(max(-1, min(1, (z - 1) / 2)))

        interval = [inv(hi), inv(lo)]
        true = phases[(p, 11, s)]
        need(interval[0] <= true <= interval[1], "spin angle calibration failed")
        out[key] = {
            "max_component_error": max(
                2 * delta(sum(c[3:])) for row in rows for c in row
            ),
            "angle": inv(sum(measured[i][i] for i in range(3))),
            "joint_99": interval,
        }
        maps[key] = measured
    return out, maps


def interval_product(x, y):
    vals = [a * b for a in x for b in y]
    return min(vals), max(vals)


def clock_contrasts(data, slots, spin):
    eps = delta(data["word_starts"])
    summary = {}
    for route, edges in data["routes"].items():
        keys = [str(e[0]) for e in edges if 11 in e]
        group = {}
        for launch in (0, 1):
            for s in (0, 1):
                lo = slots[f"{route}-native-{s}-{launch}-low"]
                hi = slots[f"{route}-native-{s}-{launch}-high"]
                a = spin[f"east-0-{s}"]
                b = spin[f"west-5-{s}"]
                weights = {
                    "0": (1.0, 1.0),
                    "5": (
                        b["joint_99"][0] / a["joint_99"][1],
                        b["joint_99"][1] / a["joint_99"][0],
                    ),
                }
                dif = [hi[k] - lo[k] for k in keys]
                bounds = [
                    interval_product((v - 2 * eps, v + 2 * eps), weights[k])
                    for k, v in zip(keys, dif)
                ]
                group[f"s{s}-r{launch}"] = {
                    "low_mean_ticks": sum(lo[k] for k in keys),
                    "high_mean_ticks": sum(hi[k] for k in keys),
                    "source_difference_in_calibrated_reference_turns": sum(
                        v * (1 if k == "0" else b["angle"] / a["angle"])
                        for k, v in zip(keys, dif)
                    ),
                    "joint_99": [sum(t[i] for t in bounds) for i in range(2)],
                    "first_arrival_cdf_high_minus_low": [
                        x - y for x, y in zip(hi["cdf"], lo["cdf"])
                    ],
                }
        for s in (0, 1):
            diffs = [
                group[f"s{s}-r{release}"][
                    "source_difference_in_calibrated_reference_turns"
                ]
                for release in (0, 1)
            ]
            ls, hs = (group[f"s{s}-r{release}"]["joint_99"] for release in (0, 1))
            group[f"s{s}-pulse_interaction"] = {
                "estimate": diffs[1] - diffs[0],
                "joint_99": [hs[0] - ls[1], hs[1] - ls[0]],
            }
        summary[route] = group
    return summary


def coeffs():
    coeff = [[1, -1, 0] + [0] * 6, [1, 1, -2] + [0] * 6]
    for n, (a, b) in enumerate([(0, 1), (0, 2), (1, 2)] * 2):
        c = [0] * 9
        c[a] = c[b] = -1
        c[3 + n] = 2
        coeff.append(c)
    return coeff


def inverse(a):
    n = len(a)
    rows = [
        [Fraction(x) for x in row] + [Fraction(i == j) for j in range(n)]
        for i, row in enumerate(a)
    ]
    for i in range(n):
        k = next((k for k in range(i, n) if rows[k][i]), None)
        if k is None:
            return None
        rows[i], rows[k] = rows[k], rows[i]
        scale = rows[i][i]
        rows[i] = [x / scale for x in rows[i]]
        for k in range(n):
            if k != i:
                f = rows[k][i]
                rows[k] = [x - f * y for x, y in zip(rows[k], rows[i])]
    return [row[n:] for row in rows]


def process_gap(prob):
    basis = coeffs()
    diagonal = [2, 6] + [2] * 6
    difference = []
    for i, measured in enumerate(basis):
        row = []
        for j, prepared in enumerate(basis):
            entry = sum(
                x * y * prob[b][a]
                for a, x in enumerate(measured)
                if x
                for b, y in enumerate(prepared)
                if y
            )
            row.append(diagonal[j] * int(i == j) - entry)
        difference.append(row)
    # Unknown coefficients of the invariant observable lie in the left kernel.
    inv = inverse(list(zip(*difference)))
    return 1 / max(sum(abs(x) for x in row) for row in inv) if inv else Fraction(0)


def rational_error_certificate(n):
    upper = Fraction(1751, 100)
    partial = sum(upper**k / math.factorial(k) for k in range(81))
    need(partial > 40000000, "elementary log bound")
    bound = Fraction(17, 100000)
    need((bound / 120) ** 2 >= upper / (2 * n), "matrix error certificate")
    return bound


def probes():
    out = [list(row) for row in IDENTITY]
    for g in (1, 1j):
        for a, b in ((0, 1), (0, 2), (1, 2)):
            out.append(
                [(x + g * y) / math.sqrt(2) for x, y in zip(IDENTITY[a], IDENTITY[b])]
            )
    return out


def tomography(data, expected, matrices):
    ps = probes()
    total = data["tomography_starts"]
    eps = delta(total)
    uncertainty = rational_error_certificate(total)
    envelopes = {}
    conditional = {}
    checks = 0
    biggest = 0.0
    for group, bank in data["tomography"].items():
        route, kernel, src, release = group.split("-")
        es = data["routes"][route]
        word = expected[f"{route}-{kernel}-1-{release}-{src}"]
        receiving = [i for i, edge in enumerate(es) if 11 in edge]
        mats = []
        for w in range(len(word)):
            u = IDENTITY
            for i in receiving:
                if w >> i & 1:
                    u = mm(material(es[i], 1, kernel, matrices), u)
            mats.append(u)
        obs = []
        double = []
        for j, row in enumerate(bank):
            obs_row = []
            double_row = []
            for k, counts in enumerate(row):
                need(sum(sum(v) for v in counts) == total, "tensor enrollment")
                yes = sum(v[1] for v in counts)
                obs_row.append(Fraction(yes, total))
                idx = [
                    w for w in range(len(word)) if all(w >> i & 1 for i in receiving)
                ]
                pos = sum(counts[w][1] for w in idx)
                den = sum(sum(counts[w]) for w in idx)
                double_row.append((pos / den, delta(den)))
                for w, v in enumerate(counts):
                    hit = min(1, abs(dot(ps[k], mv(mats[w], ps[j]))) ** 2)
                    for z, pr in zip(v, (1 - hit, hit)):
                        checks += 1
                        gap = abs(z / total - word[w] * pr)
                        biggest = max(gap, biggest)
                        need(
                            gap <= eps,
                            "independent terminal process and word law disagree",
                        )
            obs.append(obs_row)
            double.append(double_row)
        gap = process_gap(obs)
        envelopes[group] = {
            "measured_inverse_gap": float(gap),
            "simultaneous_absolute_matrix_error_bound": float(uncertainty),
            "all_traceless_observable_gap_lower": max(
                0, (10**10 * (gap - uncertainty)) // 1
            )
            / 10**10,
            "all_fixed_nonconstant_clock_H_excluded": gap > uncertainty,
        }
        conditional[group] = double
    expected_cases = {
        g: ("native" in g and (g.startswith("AB-") or g.startswith("BA-")))
        for g in envelopes
    }
    need(
        all(
            v["all_fixed_nonconstant_clock_H_excluded"] == expected_cases[g]
            for g, v in envelopes.items()
        ),
        "invariant-axis control or two-arm discriminator unresolved",
    )
    order = {}
    for k in ("native", "still", "aligned"):
        x = conditional[f"AB-{k}-p1-1"]
        y = conditional[f"BA-{k}-p1-1"]
        records = [
            (
                abs(x[j][i][0] - y[j][i][0]),
                j,
                i,
                x[j][i][0] - y[j][i][0],
                x[j][i][1] + y[j][i][1],
            )
            for i in range(9)
            for j in range(9)
        ]
        _, j, i, d, e = max(records)
        order[k] = {
            "input_id": j,
            "detector_id": i,
            "AB_minus_BA_given_both_negative": d,
            "joint_99": [d - e, d + e],
        }
    nd = data["direct_tomography_starts"]
    for key, rows in data["literal_tomography"].items():
        rt, j = key.split("-")
        ref = data["tomography"][f"{rt}-native-p1-1"][int(j)][int(j)]
        need(sum(sum(b) for b in rows) == nd, "direct detector starts")
        need(
            max(
                abs(o / nd - v / total) for a, b in zip(rows, ref) for o, v in zip(a, b)
            )
            <= delta(nd) + eps,
            "fresh direct qutrit evidence disagrees",
        )
    return envelopes, order, biggest, checks


def calibrated_transfer(spin, measured, matched):
    a = measured["east-0-1"]
    b = measured["west-5-1"]
    errors = [3 * spin[k]["max_component_error"] for k in ("east-0-1", "west-5-1")]
    bp = sum(errors) + math.prod(errors)
    max_order_error = 2 * bp * (2 + bp)
    v = probes()[matched["input_id"]]
    f = probes()[matched["detector_id"]]
    prediction = abs(dot(f, mv(mm(b, a), v))) ** 2 - abs(dot(f, mv(mm(a, b), v))) ** 2
    need(
        max(matched["joint_99"][0], prediction - max_order_error)
        <= min(matched["joint_99"][1], prediction + max_order_error),
        "single-seam calibrations miss the held recombined clock",
    )
    axes = {}
    for s in (0, 1):
        axes_here = []
        errs = []
        for key in (f"east-0-{s}", f"west-5-{s}"):
            q = measured[key]
            nonnormalized = [q[2][1] - q[1][2], q[0][2] - q[2][0], q[1][0] - q[0][1]]
            axes_here.append([x / norm(nonnormalized) for x in nonnormalized])
            errs.append(
                4
                * math.sqrt(3)
                * spin[key]["max_component_error"]
                / norm(nonnormalized)
            )
        cosine = dot(*axes_here)
        err = sum(errs)
        axes[f"s{s}"] = {
            "angle_radians": math.acos(cosine),
            "joint_99": [
                math.acos(min(1, cosine + err)),
                math.acos(max(-1, cosine - err)),
            ],
        }
    return {
        "single_arm_forecast_of_held_order_response": prediction,
        "joint_99": [prediction - max_order_error, prediction + max_order_error],
        "angle_between_material_rotation_axes": axes,
    }


def direct_confirmation(expected, spin):
    raw = json.loads((HERE / "direct-counts.json").read_bytes())
    need(
        raw["design_sha256"]
        == hashlib.sha256((HERE / "DIRECT.md").read_bytes()).hexdigest(),
        "literal confirmation protocol",
    )
    budget = 48 * (16 + 4 + 2)

    def de(n):
        return math.sqrt(math.log(2 * budget / 0.01) / (2 * n))

    groups = {}
    forecast = {}
    checks = 0
    worst = 0.0
    for name, job in raw["jobs"].items():
        route, s, release, src = name.split("-")
        n = job["n"]
        words = job["words"]
        labels = job["labels"]
        need(sum(words) == sum(labels) == n, "all direct histories retained")
        expected_key = f"{route}-native-{s}-{release}-{src}"
        for counts, target in ((words, expected[expected_key]), (labels, SOURCES[src])):
            diff = max(abs(c / n - p) for c, p in zip(counts, target))
            worst = max(worst, diff)
            need(
                diff <= de(n), "literal C++ outcomes contradict finite word prediction"
            )
            checks += len(counts)
        byslot = {
            side: sum(c for w, c in enumerate(words) if w >> idx & 1) / n
            for idx, side in zip((2, 3), ("0", "5") if route == "AB" else ("5", "0"))
        }
        for idx, side in zip((2, 3), ("0", "5") if route == "AB" else ("5", "0")):
            p = sum(x for w, x in enumerate(expected[expected_key]) if w >> idx & 1)
            need(abs(p - byslot[side]) <= de(n), "direct native slot forecast")
            checks += 1
        groups[name] = (byslot, de(n))
    need(checks == budget and len(groups) == 48, "joint direct confidence budget")
    for route in ("AB", "BA"):
        for s in (0, 1):
            angle = spin[f"west-5-{s}"]
            base = spin[f"east-0-{s}"]
            ratio = (
                angle["joint_99"][0] / base["joint_99"][1],
                angle["joint_99"][1] / base["joint_99"][0],
            )
            prices = {"0": (1.0, 1.0), "5": ratio}
            block = {}
            for release in (0, 1):
                result = {}
                for desc, terms in (
                    (
                        "from_pure",
                        [(f"p{k}", int(w) / 12) for k, w in enumerate((1, -1, -1, 1))],
                    ),
                    ("fresh_mixtures", [("high", 1), ("low", -1)]),
                ):
                    means = {}
                    errors = {}
                    for side in ("0", "5"):
                        total = error = 0.0
                        for src, w in terms:
                            bins, eps = groups[f"{route}-{s}-{release}-{src}"]
                            total += w * bins[side]
                            error += abs(w) * eps
                        means[side] = total
                        errors[side] = error
                    limits = [
                        interval_product((val - errors[k], val + errors[k]), prices[k])
                        for k, val in means.items()
                    ]
                    result[desc] = {
                        "estimate": means["0"]
                        + means["5"] * angle["angle"] / base["angle"],
                        "interval": [sum(v[i] for v in limits) for i in range(2)],
                    }
                lo, hi = (
                    result[k]["interval"] for k in ("from_pure", "fresh_mixtures")
                )
                need(
                    max(lo[0], hi[0]) <= min(lo[1], hi[1]),
                    "held mixture falls outside native pure-response prediction",
                )
                if s == 0:
                    need(lo[0] > 0, "direct pure stratum fails to establish clock sign")
                else:
                    need(
                        lo[0] <= 0 <= lo[1],
                        "protected second clock has a source-dependent response",
                    )
                block[f"release_{release}"] = result
            fs = [block[f"release_{release}"]["from_pure"] for release in (0, 1)]
            band = [
                fs[1]["interval"][0] - fs[0]["interval"][1],
                fs[1]["interval"][1] - fs[0]["interval"][0],
            ]
            if s == 0:
                need(
                    band[1] < 0,
                    "native pulse interaction unresolved on the first clock",
                )
            block["pulse_interaction"] = {
                "estimate": fs[1]["estimate"] - fs[0]["estimate"],
                "interval": band,
            }
            forecast[f"{route}-s{s}"] = block
    return {
        "native_histories": raw["histories"],
        "native_comparisons": 4 * raw["histories"],
        "checked_elementary_events": checks,
        "largest_sample_forecast_difference": worst,
        "source_responses": forecast,
        "interval_coverage": "At least 99 percent for direct event counting at fixed true clock calibration. Combining the separate 99 percent instrument calibration family gives at least 98 percent joint coverage.",
    }


def run():
    with gzip.open(HERE / "records.json.gz", "rb") as f:
        source = f.read()
        data = json.loads(source)
    m, ph, lines = ingredients(data)
    largest, expected, slots = population(data, m, lines)
    spin, calibrated = spin_calibration(data, ph)
    clocks = clock_contrasts(data, slots, spin)
    channels, order, gap, checks = tomography(data, expected, m)
    transfer = calibrated_transfer(spin, calibrated, order["native"])
    direct = direct_confirmation(expected, spin)
    fringe = reduce_fringe(HERE, hashlib.sha256(source).hexdigest(), spin)
    need(checks + 20000 < LIMIT, "statistical family smaller than tests")
    for rt in ("A", "B"):
        for s in (0, 1):
            for release in (0, 1):
                v = clocks[rt][f"s{s}-r{release}"]["joint_99"]
                need(
                    v[0] <= 0 <= v[1], "a marginal-only arm distinguished joint source"
                )
    return {
        "counts_uncompressed_sha256": hashlib.sha256(source).hexdigest(),
        "design_sha256": data["geometry"]["design_sha256"],
        "words": {
            "groups": len(data["words"]),
            "grouped_starts_per_group": data["word_starts"],
            "literal_starts": len(data["words"]) * data["direct_starts"],
            "largest_ideal_discrepancy_grouped_direct": largest,
        },
        "spin_calibrations": spin,
        "calibrated_order_and_axis": transfer,
        "fresh_native_confirmation": direct,
        "frame_compensated_receiver": fringe,
        "source_clock_response": clocks,
        "complete_receiver_channels": channels,
        "matched_clock_order": order,
        "tomography": {
            "grouped_apparatus_settings": len(data["tomography"]) * 81,
            "literal_starts": len(data["literal_tomography"])
            * data["direct_tomography_starts"],
            "largest_ideal_wordwise_discrepancy": gap,
        },
        "coverage": "At least 99 percent simultaneously. At most 100000 elementary events per sampling family share 0.005 grouped and 0.005 literal error. Stern-Gerlach signed interval radii are twice the probability bound conditional on their realized count.",
        "scientific_status": "HOLD",
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    opts = ap.parse_args()
    out = run()
    fp = HERE / "results.json"
    if opts.write:
        fp.write_text(json.dumps(out, indent=2) + "\n")
    else:
        need(json.loads(fp.read_bytes()) == out, "stored numerical report differs")
    print(
        "Maximum fixed-clock inverse-gap error",
        out["complete_receiver_channels"]["AB-native-p1-1"],
    )
    print("Order on matched terminal clicks", out["matched_clock_order"])
    for rt in ("AB", "BA"):
        print(
            rt,
            {
                s: (
                    v.get(
                        "source_difference_in_calibrated_reference_turns",
                        v.get("estimate"),
                    ),
                    v["joint_99"],
                )
                for s, v in out["source_clock_response"][rt].items()
            },
        )
