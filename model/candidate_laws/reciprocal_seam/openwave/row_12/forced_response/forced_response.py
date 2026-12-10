"""Which abelian response of an n-plus-two code admits matter with vanishing anomaly traces.

The single stock is C^n (+) C^2. A common port response a*P_p - b*Q_p + l*I has one
central direction, with charge A = a/n + l on every colour level and B = -b/2 + l on
every weak level; its trace is n*A + 2*B. A component (i, j) of the exterior module,
Lambda^i C^n (x) Lambda^j C^2, holds i colour levels and j weak levels and carries the
charge i*A + j*B, so the vacancy (0, 0) is neutral and the weak double (0, 2) carries
the weak determinant. For every set of components, read as left-handed matter, the
script solves the anomaly traces exactly for the direction (A : B).

    python -m model.candidate_laws.reciprocal_seam.openwave.row_12.forced_response.forced_response --verify
"""

from fractions import Fraction
from itertools import product
from math import comb, gcd
import json
from pathlib import Path
import sys

RECEIPT = Path(__file__).with_name("forced-response.json")
PRIMARY = Path(__file__).parents[2] / "row_01" / "primary-charge-transport.json"
WEAK_SINGLE = (0, 1)
DIM2 = (1, 2, 1)


def components(n):
    return [(i, j) for i in range(n + 1) for j in range(3)]


def dynkin2(n, i):
    """Twice the Dynkin index of Lambda^i C^n."""
    return comb(n - 2, i - 1) if 0 < i < n else 0


def cubic_index(n, i):
    """Cubic anomaly of Lambda^i C^n, with the fundamental at one."""
    if n < 3 or not 0 < i < n:
        return 0
    return comb(n - 3, i - 1) - (comb(n - 3, i - 2) if i >= 2 else 0)


def primitive(a, b):
    """The direction (a : b) as coprime integers with a fixed sign."""
    a, b = Fraction(a), Fraction(b)
    scale = a.denominator * b.denominator // gcd(a.denominator, b.denominator)
    a, b = int(a * scale), int(b * scale)
    g = gcd(a, b)
    a, b = a // g, b // g
    if a < 0 or (a == 0 and b < 0):
        a, b = -a, -b
    return a, b


def rational_roots(coefficients):
    """Rational roots of an integer polynomial given from the leading coefficient down."""
    coefficients = list(coefficients)
    roots = set()
    while coefficients and coefficients[-1] == 0:
        coefficients.pop()
        roots.add(Fraction(0))
    while coefficients and coefficients[0] == 0:
        coefficients.pop(0)
    if len(coefficients) < 2:
        return roots
    lead, const = abs(coefficients[0]), abs(coefficients[-1])
    for p in range(1, const + 1):
        if const % p:
            continue
        for q in range(1, lead + 1):
            if lead % q:
                continue
            for root in (Fraction(p, q), Fraction(-p, q)):
                value = Fraction(0)
                for c in coefficients:
                    value = value * root + c
                if value == 0:
                    roots.add(root)
    return roots


def traces(n, members):
    """The charge-free traces and the coefficient pairs of the charged ones."""
    colour_cubic = sum(cubic_index(n, i) * DIM2[j] for i, j in members)
    doublets = sum(comb(n, i) for i, j in members if j == 1)
    if n == 2:  # two colour levels: the colour group has its own doublet parity and no cubic trace
        colour_cubic = sum(DIM2[j] for i, j in members if i == 1) % 2
    colour = [sum(dynkin2(n, i) * DIM2[j] * x for (i, j), x in zip(members, axis)) for axis in (
        [i for i, _ in members], [j for _, j in members])]
    weak = [sum(comb(n, i) * x for (i, j), x in zip(members, axis) if j == 1) for axis in (
        [i for i, _ in members], [j for _, j in members])]
    gravity = [sum(comb(n, i) * DIM2[j] * x for (i, j), x in zip(members, axis)) for axis in (
        [i for i, _ in members], [j for _, j in members])]
    cube = [0, 0, 0, 0]  # coefficients of A^3, A^2 B, A B^2, B^3
    for i, j in members:
        d = comb(n, i) * DIM2[j]
        cube[0] += d * i ** 3
        cube[1] += d * 3 * i * i * j
        cube[2] += d * 3 * i * j * j
        cube[3] += d * j ** 3
    return colour_cubic, doublets, tuple(colour), tuple(weak), tuple(gravity), tuple(cube)


def directions(n, members, full=True):
    """Directions (A : B) on which every trace of the set vanishes; None if a charge-free trace fails.

    With full=False only the four traces of the Lean statement are used: the cubic colour trace,
    the parity of the doublet count, and the mixed colour and weak traces."""
    colour_cubic, doublets, colour, weak, gravity, cube = traces(n, members)
    if colour_cubic != 0 or doublets % 2:
        return None
    rows = [row for row in ((colour, weak, gravity) if full else (colour, weak)) if row != (0, 0)]

    def cube_at(a, b):
        return cube[0] * a ** 3 + cube[1] * a * a * b + cube[2] * a * b * b + cube[3] * b ** 3

    if rows:
        a, b = rows[0][1], -rows[0][0]
        if any(row[0] * a + row[1] * b for row in rows):
            return set()
        if full and cube_at(a, b):
            return set()
        return {primitive(a, b)}
    if not full or cube == (0, 0, 0, 0):
        return {"every direction"}
    found = {primitive(root, 1) for root in rational_roots(cube)}
    if cube[0] == 0:
        found.add((1, 0))
    return found


def subsets(n):
    parts = components(n)
    for mask in product((0, 1), repeat=len(parts)):
        members = [c for c, bit in zip(parts, mask) if bit]
        if members:
            yield members


def survey(n, full=True):
    """Count the sets by direction, split by whether the weak single is a member."""
    balanced = primitive(2, -n)
    table = {}
    passing = 0
    for members in subsets(n):
        found = directions(n, members, full)
        if found is None:
            continue
        passing += 1
        for direction in found:
            key = "every direction" if direction == "every direction" else f"{direction[0]}:{direction[1]}"
            entry = table.setdefault(key, {"sets": 0, "with_weak_single": 0, "with_charged_doublet": 0, "example": None})
            entry["sets"] += 1
            if WEAK_SINGLE in members:
                entry["with_weak_single"] += 1
            if direction != "every direction" and any(
                    j == 1 and i * direction[0] + j * direction[1] for i, j in members):
                entry["with_charged_doublet"] += 1
            if entry["example"] is None or len(members) < len(entry["example"]):
                entry["example"] = [list(c) for c in members]
    key = f"{balanced[0]}:{balanced[1]}"
    return {
        "levels": [n, 2],
        "traces": "all six" if full else "four of the Lean statement",
        "sets_passing_charge_free_traces": passing,
        "balanced_direction": key,
        "by_direction": dict(sorted(table.items())),
        "unbalanced_sets_with_weak_single": sum(
            entry["with_weak_single"] for name, entry in table.items() if name != key),
        "unbalanced_sets_with_charged_doublet": sum(
            entry["with_charged_doublet"] for name, entry in table.items() if name != key),
        "balanced_sets_with_weak_single": table.get(key, {}).get("with_weak_single", 0),
    }


def low_loads(n=3):
    """Sets of components of load at most two that contain the weak single: how many pass the charge-free traces."""
    parts = [c for c in components(n) if sum(c) <= 2 and c != WEAK_SINGLE]
    passing = 0
    for mask in product((0, 1), repeat=len(parts)):
        members = [WEAK_SINGLE] + [c for c, bit in zip(parts, mask) if bit]
        if directions(n, members) is not None:
            passing += 1
    registered = [(0, 0), (1, 0), (0, 1), (0, 2)]
    colour_cubic, doublets = traces(n, registered)[:2]
    return {
        "sets_of_load_at_most_two_with_weak_single": 2 ** len(parts),
        "passing_the_charge_free_traces": passing,
        "registered_states": [list(c) for c in registered],
        "registered_cubic_colour_trace": colour_cubic,
        "registered_doublet_count": doublets,
    }


def copies(most=2, n=3):
    """Up to `most` copies of each component, the weak single at least once: directions that solve."""
    parts = components(n)
    weak = parts.index(WEAK_SINGLE)
    found = {"four traces": {}, "six traces": {}}
    passing = 0
    for counts in product(range(most + 1), repeat=len(parts)):
        if counts[weak] == 0:
            continue
        members = [c for c, k in zip(parts, counts) for _ in range(k)]
        for name, full in (("four traces", False), ("six traces", True)):
            solved = directions(n, members, full)
            if solved is None:
                break
            if name == "four traces":
                passing += 1
            for direction in solved:
                key = f"{direction[0]}:{direction[1]}"
                entry = found[name].setdefault(key, {"sets": 0, "with_charged_weak_single": 0})
                entry["sets"] += 1
                if direction[1] != 0:
                    entry["with_charged_weak_single"] += 1
    return {
        "copies_of_each_component_at_most": most,
        "sets_passing_charge_free_traces": passing,
        "four traces": dict(sorted(found["four traces"].items())),
        "six traces": dict(sorted(found["six traces"].items())),
    }


def registered_terms():
    """Loads that the 49 primary services of the law move, from the row 1 transport record."""
    colour = {"red", "green", "blue"}

    def loads(pair):
        return (sum(x in colour for x in pair),
                sum((x in ("upper", "lower")) + 2 * (x == "double") for x in pair),
                sum((x == "upper") - (x == "lower") for x in pair))

    record = json.loads(PRIMARY.read_text())
    out = {}
    for name in ("native_primary", "changed_quiet_equal_load_swap"):
        inputs = record[name]["local_records"]
        outcomes = [(row["before"], outcome["after"]) for row in inputs for outcome in row["outcomes"]]
        changed = [sum(loads(before)[k] != loads(after)[k] for before, after in outcomes) for k in range(3)]
        out[name] = {
            "inputs": len(inputs),
            "outcomes": len(outcomes),
            "outcomes_that_change_the_colour_load_of_the_pair": changed[0],
            "outcomes_that_change_the_weak_load_of_the_pair": changed[1],
            "outcomes_that_change_upper_minus_lower_of_the_pair": changed[2],
        }
    return out


def colour_reading(a, b):
    """Colour charge in units of e once the weak levels are calibrated to 0 and -e."""
    return Fraction(-a) / (2 * b) if b else None


def response_direction(colour_weight, weak_weight, offset, n=3):
    """Central direction of the common response colour_weight*P - weak_weight*Q + offset*I."""
    return (Fraction(colour_weight, n) + offset, Fraction(-weak_weight, 2) + offset)


def alternatives(n=3):
    """The registered response and the alternatives named by the audit of 8 December 2026."""
    solved = {}
    for members in subsets(n):
        found = directions(n, members)
        if found and WEAK_SINGLE in members:
            for direction in found:
                solved.setdefault(direction, 0)
                solved[direction] += 1
    rows = []
    cases = [("P - Q", 1, 1, Fraction(0)), ("P - 2Q", 1, 2, Fraction(0))]
    cases += [(f"P - Q + ({offset})I", 1, 1, offset) for offset in (
        Fraction(1, 7), Fraction(-1, 5), Fraction(1, 2), Fraction(1), Fraction(-2))]
    for name, colour_weight, weak_weight, offset in cases:
        a, b = response_direction(colour_weight, weak_weight, offset, n)
        direction = primitive(a, b)
        rows.append({
            "response": name,
            "trace": str(n * a + 2 * b),
            "direction": f"{direction[0]}:{direction[1]}",
            "anomaly_free_sets_with_weak_single": solved.get(direction, 0),
            "colour_reading_in_e": str(colour_reading(a, b)),
        })
    return rows


def compute():
    return {
        "statement": "A set of exterior components of the n-plus-two code that contains the weak single "
                     "has vanishing anomaly traces only on the direction n*A + 2*B = 0.",
        "three_plus_two_four_traces": survey(3, full=False),
        "three_plus_two": survey(3),
        "alternatives": alternatives(3),
        "controls": {str(n): survey(n) for n in (2, 4, 5)},
        "low_loads": low_loads(3),
        "copies": copies(2, 3),
        "registered_terms": registered_terms(),
        "colour_reading_on_the_balanced_direction": {str(n): str(colour_reading(2, -n)) for n in (2, 3, 4, 5)},
    }


def main(argv):
    result = compute()
    text = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if "--verify" in argv:
        if RECEIPT.read_text() != text:
            print("forced-response.json differs from the recomputed result")
            return 1
        print("forced-response.json matches the recomputed result")
        return 0
    RECEIPT.write_text(text)
    print(text)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
