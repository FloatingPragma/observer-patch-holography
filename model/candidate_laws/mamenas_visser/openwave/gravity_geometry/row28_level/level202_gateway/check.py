"""Independently enclose local proper angular assignments on the registered geodesic tower."""

import argparse
from functools import lru_cache
from fractions import Fraction
import hashlib
from itertools import permutations
import json
import math
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from source_rules import verify_inputs  # noqa: E402

BITS = 1152
S = 1 << BITS
ZERO = (0, 0)
ONE = (S, S)
PERMS = tuple(permutations(range(12), 3))


def need(a, msg):
    if not a:
        raise ValueError(msg)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def plus(a, b):
    return a[0] + b[0], a[1] + b[1]


def minus(a, b):
    return a[0] - b[1], a[1] - b[0]


def neg(a):
    return -a[1], -a[0]


def mult(a, b):
    s = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return min(s) >> BITS, -((-max(s)) >> BITS)


def sq(a):
    if a[0] >= 0:
        lo, hi = a[0] ** 2, a[1] ** 2
    elif a[1] <= 0:
        lo, hi = a[1] ** 2, a[0] ** 2
    else:
        lo, hi = 0, max(a[0] ** 2, a[1] ** 2)
    return lo >> BITS, -((-hi) >> BITS)


def divided(a, b):
    need(b[0] > 0, "division requires positive lower bound")
    bottom = b[1] if a[0] >= 0 else b[0]
    top = b[0] if a[1] >= 0 else b[1]
    return (a[0] << BITS) // bottom, -(((-a[1]) << BITS) // top)


def root(a):
    need(a[0] >= 0, "negative squared length")
    return math.isqrt(a[0] << BITS), math.isqrt(a[1] << BITS) + 1


def half(a):
    return a[0] // 2, -((-a[1]) // 2)


def scalar_sum(x):
    return sum(a for a, _ in x), sum(b for _, b in x)


def dot(x, y):
    return scalar_sum([mult(a, b) for a, b in zip(x, y)])


def norm(x):
    return root(scalar_sum([sq(a) for a in x]))


def unit(x):
    n = norm(x)
    return tuple(divided(a, n) for a in x)


def add(x, y):
    return tuple(plus(a, b) for a, b in zip(x, y))


def sub(x, y):
    return tuple(minus(a, b) for a, b in zip(x, y))


def cross(x, y):
    return tuple(
        minus(
            mult(x[(i + 1) % 3], y[(i + 2) % 3]), mult(x[(i + 2) % 3], y[(i + 1) % 3])
        )
        for i in range(3)
    )


def power_lower(n):
    return n.bit_length() - 1 - BITS if n > 0 else None


def rational(a, b):
    return (a * S) // b, -((-a * S) // b)


def log_reduced(num, den):
    # Exact positive atanh series on [1,2] and a geometric remainder.
    need(den <= num <= 2 * den, "invalid logarithm reduction")
    z = rational(num - den, num + den)
    z2 = sq(z)
    term = z
    total = ZERO
    for j in range(48):
        k = 2 * j + 1
        total = plus(total, (term[0] // k, -((-term[1]) // k)))
        term = mult(term, z2)
    # ln(x)=2 sum z^(2j+1)/(2j+1); z<=1/3, so remainder <=3/(97*3^97).
    return 2 * total[0], 2 * total[1] + rational(3, 97 * 3**97)[1]


LOG_TWO = log_reduced(2, 1)


def log_ratio(num, den):
    power = num.bit_length() - den.bit_length()
    if power >= 0:
        den <<= power
    else:
        num <<= -power
    if num < den:
        num *= 2
        power -= 1
    scaled = (
        min(power * LOG_TWO[0], power * LOG_TWO[1]),
        max(power * LOG_TWO[0], power * LOG_TWO[1]),
    )
    return plus(log_reduced(num, den), scaled)


def quiet_information(band):
    count = 256
    den = 3**count * 2**count
    answer = ZERO
    p_sum = q_sum = 0
    for k in range(count + 1):
        p = math.comb(count, k) * 2 ** (2 * count - k)
        q = math.comb(count, k) * 3**count
        p_sum += p
        q_sum += q
        for selected in (p, q):
            answer = plus(
                answer,
                mult(rational(selected, 2 * den), log_ratio(2 * selected, p + q)),
            )
    need(
        p_sum == q_sum == den and answer[0] > 0, "exact stopped comparison populations"
    )
    outden = 10**16

    def decimal_bound(a):
        return [str(a[0] * outden // S), str(-((-a[1] * outden) // S))]

    per_triangle = mult(
        rational(3 * band["lower_numerator"], 2 * band["grid_denominator"]), answer
    )
    return {
        "deadline": count,
        "equal_prior_p_equal_sector": "1/3",
        "opposite_sector": "1/2",
        "decimal_denominator": str(outden),
        "nats_per_silent_gateway_numerators": decimal_bound(answer),
        "population_floor_using_99_lower_numerators": decimal_bound(per_triangle),
    }


def selected():
    raw = json.loads((HERE / "addresses.json").read_bytes())
    size = 3 * 20 * 4**202
    limit = (1 << size.bit_length()) - 1
    need(
        raw["protocol_sha256"] == sha(HERE / "DESIGN.md")
        and int(raw["population"]) == size,
        "registered population",
    )
    chosen = []
    for draw in raw["draws"]:
        val = int(draw["b"], 16) & limit
        need(
            draw["v"] == (str(val) if val < size else None)
            and len(draw["b"]) == 2 * ((size.bit_length() + 7) // 8),
            "unbiased rejection ledger",
        )
        if val < size:
            chosen.append(divmod(val, 3))
    need(
        len(chosen) == 32 and raw["draws"][-1]["v"] is not None,
        "held sample enrollment",
    )
    return [(f"held-{i + 1:02}", a, s) for i, (a, s) in enumerate(chosen)] + [
        (f"{tag}-slot{s}", a, s)
        for tag, a in (("center", 4**202 - 1), ("corner", 0))
        for s in range(3)
    ]


class Sphere:
    def __init__(self, data):
        literal = data["geometric_literals"]
        phi = half(plus(ONE, root((5 * S, 5 * S))))
        trans = {0: ZERO, 1: ONE, -1: neg(ONE), 2: phi, -2: neg(phi)}
        vertices = tuple(
            unit(tuple(trans[v] for v in xyz)) for xyz in literal["BASE_VERTICES"]
        )
        fs = []
        for i, j, k in literal["BASE_FACES"]:
            orientation = dot(vertices[i], cross(vertices[j], vertices[k]))
            need(orientation[0] > 0 or orientation[1] < 0, "outward root ambiguity")
            fs.append((i, j, k) if orientation[0] > 0 else (i, k, j))
        self.vertices = vertices
        self.faces = fs
        directed = {
            (f[i], f[(i + 1) % 3]): (n, i) for n, f in enumerate(fs) for i in range(3)
        }
        self.base = [
            tuple(directed[f[(i + 1) % 3], f[i]] for i in range(3)) for f in fs
        ]
        for k, row in enumerate(self.base):
            need(
                [x[0] for x in row] == data["root_neighbors"][k]
                and [x[1] for x in row] == data["root_reverse_slots"][k],
                "USB and independent root slots",
            )
        labels = literal["BASE_VERTICES"]
        self.anti = [
            next(i for i, row in enumerate(labels) if row == [-x for x in abc])
            for abc in labels
        ]
        need(
            self.anti == data["native_generator_antipodes"],
            "angular-rule labels and native generator antipodes",
        )

    @lru_cache(maxsize=None)
    def peer(self, level, face, slot):
        if level == 0:
            return self.base[face][slot]
        parent, child = divmod(face, 4)
        if child == 3:
            return 4 * parent + (slot + 1) % 3, 1
        if slot == 1:
            return 4 * parent + 3, (child + 2) % 3
        left = slot == 0
        other, back = self.peer(level - 1, parent, child if left else (child - 1) % 3)
        return 4 * other + ((back + 1) % 3 if left else back), (2 if left else 0)

    @lru_cache(maxsize=None)
    def triangle(self, level, face):
        if level == 0:
            return tuple(self.vertices[j] for j in self.faces[face])
        parent, k = divmod(face, 4)
        v = self.triangle(level - 1, parent)
        if k == 3:
            return tuple(unit(add(v[j], v[(j + 1) % 3])) for j in range(3))
        return v[k], unit(add(v[k], v[(k + 1) % 3])), unit(add(v[(k + 2) % 3], v[k]))

    @lru_cache(maxsize=None)
    def center(self, level, face):
        a, b, c = self.triangle(level, face)
        return unit(add(add(a, b), c))

    @lru_cache(maxsize=None)
    def assign(self, level, face):
        a, b, c = self.triangle(level, face)
        # Taking differences avoids the cancellation of nearly collinear vertices.
        orient = dot(a, cross(sub(b, a), sub(c, a)))
        need(orient[0] > 0, "refined triangle orientation or precision")
        n = self.center(level, face)
        z = n[2]
        ab = (
            min(abs(z[0]), abs(z[1])) if z[0] * z[1] > 0 else 0,
            max(abs(z[0]), abs(z[1])),
        )
        if 10 * ab[0] > 9 * S:
            ref = (ONE, ZERO, ZERO)
        elif 10 * ab[1] <= 9 * S:
            ref = (ZERO, ZERO, ONE)
        else:
            raise ValueError("tangent frame threshold unresolved")
        tx = unit(cross(ref, n))
        ty = cross(n, tx)
        scores = []
        separations = []
        radials = []
        for j in range(3):
            other, slot = self.peer(level, face, j)
            need(self.peer(level, other, slot) == (face, j), "reciprocal gateway slot")
            v = self.triangle(level, other)
            u = self.triangle(level, face)
            for left, right in ((u[j], v[(slot + 1) % 3]), (u[(j + 1) % 3], v[slot])):
                need(
                    all(
                        max(x[0], y[0]) <= min(x[1], y[1]) for x, y in zip(left, right)
                    ),
                    "shared mesh corners",
                )
            delta = sub(self.center(level, other), n)
            size = norm(delta)
            unit_delta = tuple(divided(t, size) for t in delta)
            tangent_x = dot(unit_delta, tx)
            tangent_y = dot(unit_delta, ty)
            # (q-p)·p/|q-p| = -|q-p|/2 for unit p,q. Check the direct enclosure too.
            radial = neg(half(size))
            native = dot(unit_delta, n)
            radial = (max(native[0], radial[0]), min(native[1], radial[1]))
            need(radial[0] <= radial[1] < 0, "signed radial component inconsistent")
            scores.append(
                [
                    dot((tangent_x, tangent_y, radial), direction)
                    for direction in self.vertices
                ]
            )
            separations.append(size)
            radials.append(radial)
        best = None
        poss = []
        triples = []
        for i, j, k in PERMS:
            s = plus(plus(scores[0][i], scores[1][j]), scores[2][k])
            triples.append((s, i, j, k))
            if best is None or s[0] > best:
                best = s[0]
        for s, i, j, k in triples:
            if s[1] >= best:
                poss.append((i, j, k))
        choices = []
        margins = []
        for j in range(3):
            possible = sorted(set(p[j] for p in poss))
            choices.append(possible)
            if len(possible) > 1:
                margins.append(None)
                continue
            upper = max(row[0][1] for row in triples if row[j + 1] != possible[0])
            need(best > upper, "undischarged distinct-port inequality")
            margins.append(best - upper)
        return {
            "possible": choices,
            "margin": margins,
            "assignment_count": len(poss),
            "max_lower": best,
            "score_matrix": scores,
            "chord": separations,
            "radial": radials,
        }

    def end(self, level, face, s):
        a = self.assign(level, face)
        margin = a["margin"][s]
        dist = a["chord"][s]
        # Power-of-two lower bounds and integer endpoints remain checkable without floats.
        return {
            "address": str(face),
            "slot": s,
            "ports": a["possible"][s],
            "lower_margin_power2": None if margin is None else power_lower(margin),
            "possible_cell_assignments": a["assignment_count"],
            "chord_lower_power2": power_lower(dist[0]),
            "chord_upper_power2": power_lower(dist[1]) + 1,
        }

    def binary64_control(self, level, face):
        locations = [face] + [self.peer(level, face, s)[0] for s in range(3)]
        words = []
        for cell in locations:
            point = self.center(level, cell)
            rounded = []
            for lo, hi in point:
                lower, upper = float(Fraction(lo, S)), float(Fraction(hi, S))
                need(lower == upper, "binary64 rounding cell unresolved in cross-check")
                rounded.append(lower.hex())
            words.append(tuple(rounded))
        return {
            "rounded_endpoint_centres": [list(x) for x in words],
            "three_binary64_chord_differences_zero": all(x == words[0] for x in words),
        }

    def evidence(self, face, slot):
        cert = self.assign(202, face)
        margin = cert["margin"][slot]
        scale = 10**70

        def decimal(v):
            return [str(v[0] * scale // S), str(-((-v[1] * scale) // S))]

        return {
            "address": str(face),
            "slot": slot,
            "all_selected_ports": cert["possible"],
            "decimal_denominator": str(scale),
            "three_by_twelve_source_score_bounds": [
                [decimal(score) for score in row] for row in cert["score_matrix"]
            ],
            "dyadic_bits": BITS,
            "winning_lower_numerator": str(cert["max_lower"]),
            "largest_competing_upper_numerator": str(cert["max_lower"] - margin)
            if margin is not None
            else None,
        }


def calibrate(sphere, inputs, addresses):
    output = {}
    for level in (0, 1, 2, 6, 12, 13):
        rows = []
        for name, face, s in addresses:
            m = face >> (2 * (202 - level))
            v, k = sphere.peer(level, m, s)
            labels = inputs["archived_endpoint_bytes"][str(level)]
            original = labels[str(m)][s]
            other = labels[str(v)][k]
            need(
                original % 16 == other // 16 and original // 16 == other % 16,
                "opposite USB receipts",
            )
            ends = [sphere.end(level, m, s), sphere.end(level, v, k)]
            expected = [original % 16, original // 16]
            rows.append(
                {
                    "id": name,
                    "ends": ends,
                    "archived": expected,
                    "enclosed": [x in q["ports"] for x, q in zip(expected, ends)],
                }
            )
        output[str(level)] = {
            "ended_comparisons": 2 * len(rows),
            "strict_matches": sum(
                len(e["ports"]) == 1 and ok
                for row in rows
                for e, ok in zip(row["ends"], row["enclosed"])
            ),
            "unresolved_but_compatible": sum(
                len(e["ports"]) > 1 and ok
                for row in rows
                for e, ok in zip(row["ends"], row["enclosed"])
            ),
            "incompatible": sum(not ok for row in rows for ok in row["enclosed"]),
            "rows": rows,
        }
    return output


def cp_lower(k, n):
    # Exact integer comparison of the one-sided binomial survival probability to 1/100.
    den = 10**8
    if k == 0:
        return {"lower_numerator": 0, "upper_numerator": 0, "grid_denominator": den}
    left, right = 0, den

    def numer_at(m):
        return sum(
            math.comb(n, j) * m**j * (den - m) ** (n - j) for j in range(k, n + 1)
        )

    while right - left > 1:
        m = (left + right) // 2
        tail = numer_at(m)
        if 100 * tail <= den**n:
            left = m
        else:
            right = m
    a, b = numer_at(left), numer_at(right)
    denom = den**n
    need(100 * a <= denom < 100 * b, "integer inverse binomial bracketing")
    return {
        "lower_numerator": left,
        "upper_numerator": right,
        "grid_denominator": den,
        "tail_lower_numerator": str(a),
        "tail_upper_numerator": str(b),
        "tail_denominator": str(denom),
        "confidence": "99/100",
    }


def investigate(sphere, addresses):
    result = []
    for name, face, s in addresses:
        remote, k = sphere.peer(202, face, s)
        e1 = sphere.end(202, face, s)
        e2 = sphere.end(202, remote, k)
        bits = {
            sphere.anti[left] == right for left in e1["ports"] for right in e2["ports"]
        }
        result.append(
            {
                "id": name,
                "at": e1,
                "peer": e2,
                "status": ({True} == bits and "silent")
                or ({False} == bits and "active")
                or "unresolved",
            }
        )
    held = [r for r in result if r["id"].startswith("held-")]
    counts = {
        k: sum(r["status"] == k for r in held)
        for k in ("silent", "active", "unresolved")
    }
    witness = next((r for r in held if r["status"] == "silent"), None)
    sample_bound = cp_lower(counts["silent"], len(held))
    detailed = {}
    for item in result:
        if item["id"] in (
            "held-01",
            "corner-slot1",
            next((i["id"] for i in held if i["status"] == "active"), None),
        ):
            detailed[item["id"]] = [
                sphere.evidence(int(e["address"]), e["slot"])
                for e in (item["at"], item["peer"])
            ]
    return {
        "population_oriented_edges": str(3 * 20 * 4**202),
        "held": counts,
        "exact_witness": witness,
        "first_active_control": next(
            (r for r in held if r["status"] == "active"), None
        ),
        "one_sided_99_population_fraction_lower": sample_bound["lower_numerator"]
        / sample_bound["grid_denominator"],
        "exact_binomial_inversion": sample_bound,
        "complete_sign_information": quiet_information(sample_bound),
        "rounded_centre_control": sphere.binary64_control(202, addresses[0][1]),
        "rows": result,
        "witness_score_matrices": detailed,
    }


def run(calibration_only):
    data = json.loads((HERE / "inputs.json").read_bytes())
    verify_inputs(data)
    need(
        data["address_ledger_sha256"] == sha(HERE / "addresses.json"),
        "calibration and address ledger",
    )
    sphere = Sphere(data)
    addresses = selected()
    cal = calibrate(sphere, data, addresses)
    if calibration_only:
        return cal
    need(
        json.loads((HERE / "calibration.json").read_bytes()) == cal,
        "source calibration has changed",
    )
    return {
        "grid_bits": BITS,
        "inputs_sha256": sha(HERE / "inputs.json"),
        "calibration_sha256": sha(HERE / "calibration.json"),
        "assignment": investigate(sphere, addresses),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--calibrate", action="store_true")
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    result = run(a.calibrate)
    path = HERE / ("calibration.json" if a.calibrate else "results.json")
    if a.write:
        path.write_text(
            json.dumps(result, sort_keys=True, separators=(",", ":")) + "\n"
        )
    else:
        need(json.loads(path.read_bytes()) == result, "stored certificate differs")
    if a.calibrate:
        print(
            {
                k: {
                    key: v[key]
                    for key in (
                        "strict_matches",
                        "unresolved_but_compatible",
                        "incompatible",
                    )
                }
                for k, v in result.items()
            }
        )
    else:
        print(
            result["assignment"]["held"],
            result["assignment"]["one_sided_99_population_fraction_lower"],
            result["assignment"]["exact_witness"],
        )
