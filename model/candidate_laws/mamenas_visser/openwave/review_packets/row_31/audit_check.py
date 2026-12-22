"""Independent OW-31 material-reference audit on a twelve-port cycle.

Run with Python 3. An optional --mutate replaces every summed sign instrument
with a deterministic interchange and has to trip the same record assertions.
The cross-return uses the arm-specific coherent test for the original material.
No author or OpenWave code is imported.
"""
import argparse
import json
from fractions import Fraction
from itertools import permutations
from math import log, sqrt
from pathlib import Path
from random import Random


PORTS = 12
WORDS = list(permutations(range(PORTS), 2))  # ordered sites of red, blue
INDEX = {w: i for i, w in enumerate(WORDS)}


def adjacent_interchange(i):
    a, b = i, (i + 1) % PORTS
    relabel = list(range(PORTS))
    relabel[a], relabel[b] = b, a
    return [INDEX[relabel[r], relabel[s]] for r, s in WORDS]


# First compare between dimers, then within. Both end analyses are invariant
# under each within-dimer interchange.
MATCHINGS = [adjacent_interchange(i) for i in (*range(1, PORTS, 2), *range(0, PORTS, 2))]


def launch(gap):
    wave = []
    for red, blue in WORDS:
        rd, bd = red // 2, blue // 2
        if (bd - rd) % 6 == gap:
            wave.append((-1) ** rd)
        elif (rd - bd) % 6 == gap:
            wave.append((-1) ** bd)
        else:
            wave.append(0)
    return wave


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def matched_signs_once(left, right):
    """Enumerate the common public sign histories and their coherent returns."""
    norms = dot(left, left) * dot(right, right)
    terms = [0, 0]
    surviving = [0, 0]

    def visit(j, a, b, saw_minus):
        if j == len(MATCHINGS):
            weight = dot(left, a) * dot(right, b)
            terms[saw_minus] += weight
            surviving[saw_minus] += weight != 0
            return
        relabel = MATCHINGS[j]
        for sign in (1, -1):
            aa = [x + sign * a[k] for x, k in zip(a, relabel)]
            bb = [x + sign * b[k] for x, k in zip(b, relabel)]
            if any(aa) and any(bb):
                visit(j + 1, aa, bb, saw_minus or sign == -1)

    visit(0, left, right, False)
    scales = norms * 4 ** len(MATCHINGS)
    return tuple(Fraction(x, scales) for x in terms), surviving


def full_period_records(left, right, periods, deterministic):
    """Propagate every entry of the red-blue arm coherence as an integer."""
    initial = [a * b for a in left for b in right]
    norm = dot(initial, initial)
    size = len(WORDS)
    simultaneous = [
        [i * size + j for i in relabel for j in relabel] for relabel in MATCHINGS
    ]
    scale = 1
    x = initial
    out = [Fraction(1)]
    for _ in range(periods):
        for relabel in simultaneous:
            if deterministic:
                x = [x[k] for k in relabel]
            else:
                x = [v + x[k] for v, k in zip(x, relabel)]
                scale *= 2
        out.append(Fraction(dot(initial, x), norm * scale))
    return out


def complete_monotonicity(values):
    level = values
    while level:
        if min(level) < 0:
            return False
        level = [a - b for a, b in zip(level, level[1:])]
    return True


def fixed_stock_identity_weight(wave):
    counts = []
    for i in range(PORTS):
        observed = [0, 0, 0]
        for (red, blue), value in zip(WORDS, wave):
            colour = 1 if i == red else 2 if i == blue else 0
            observed[colour] += value * value
        total = sum(observed)
        purity = sum(Fraction(c, total) ** 2 for c in observed)
        counts.append((1 - purity) / 2)
    # Tracing the other ports distinguishes all three possibilities because
    # the full material contains exactly one red and one blue. Repeating
    # independent copies of this launch for the ancillary bank is essential.
    assert counts == [Fraction(7, 48)] * PORTS
    both_minus = counts[0] ** 2
    return (both_minus / 2) ** len(MATCHINGS)


def passive_disk():
    p = Fraction(7, 48) ** 2
    a = p / (1 + p)
    coeff = {1: 1, -1: -p}
    # Equality of the two CP decompositions on each +/− matrix block.
    for row in (1, -1):
        for col in (1, -1):
            source = int(row == col == 1) + p * int(row == col == -1)
            split = a + coeff[row] * coeff[col] / (1 + p)
            assert source == split
    # For a line of phase 2π/3, |1−z|² = 1+r+r². The bistochastic
    # contraction and the twelve-step Hilbert-space triangle inequality
    # give r² + c |1−z|² <= 1 for every pole of the fixed-bank material.
    c = a / (1 - a) / len(MATCHINGS)

    def excess(r):
        return r*r + c * (1 + r + r*r) - 1

    assert c == Fraction(49, 27648)
    assert excess(Fraction(99734, 100000)) < 0 < excess(Fraction(99735, 100000))
    assert excess(1) == 3*c > 0
    return c


def compare_receipt(path, same, separated, cross, signs, changed):
    packet = json.loads(path.read_text())
    aa = full_period_records(same, same, 6, False)
    cc = full_period_records(separated, separated, 6, False)
    for name, expected, one in (
        ("compact_reference", aa, matched_signs_once(same, same)[0]),
        ("separated_reference", cross, signs),
    ):
        record = packet[name]
        assert list(map(Fraction, record["real_contrast"])) == expected
        assert list(map(Fraction, record["imaginary_contrast"])) == [0] * len(expected)
        assert Fraction(record["all_plus_contrast_at_one"]) == one[0]
        assert Fraction(record["histories_with_a_minus_at_one"]) == one[1]
        assert list(map(Fraction, record["changed_swap_real"])) == changed
        values = expected
        for observed in record["minimum_of_each_alternating_difference"]:
            assert min(values) == Fraction(observed)
            values = [a - b for a, b in zip(values, values[1:])]
        assert not values
    for p, q, contrast, observed in zip(aa, cc, cross, packet["separated_reference"]["banks"]):
        admit = (p + q) / 2
        assert list(map(Fraction, observed["X"])) == [(admit + contrast)/2, (admit - contrast)/2, 1-admit]
        assert list(map(Fraction, observed["Y"])) == [admit/2, admit/2, 1-admit]
    draws = packet["simulated_material_returns"]
    size = draws["shots_per_bank"]
    assert size == 65536
    max_error = 0
    for laboratory, stops in draws["plus_minus_complement"].items():
        sampler = Random(int(laboratory))
        for stop, measurements in stops.items():
            for axis, bins in measurements.items():
                weights = list(map(Fraction, packet["separated_reference"]["banks"][int(stop)][axis]))
                outcomes = sampler.choices(range(3), weights=list(map(float, weights)), k=size)
                assert [outcomes.count(i) for i in range(3)] == bins
                max_error = max(max_error, *(abs(v/size - float(w)) for v, w in zip(bins, weights)))
    width = sqrt(log(2 * 24 / .01) / (2 * size))
    assert abs(width - draws["simultaneous_99pct_half_width"]) < 1e-12
    assert max_error < width
    passive = packet["passive_fixed_stock"]
    assert Fraction(passive["like_minus"]) == Fraction(7, 48)
    assert Fraction(passive["independent_double_minus"]) == Fraction(49, 2304)
    assert Fraction(passive["disk_coefficient"]) == passive_disk()
    data = [count for pair in passive["AA_BB_negative_draws"].values() for count in pair]
    n = passive["shots_per_like_bank"]
    interval = sqrt(log(2 * len(data) / .01) / (2 * n))
    assert abs(interval - passive["simultaneous_99pct_half_width"]) < 1e-12
    c = (max(0, min(data)/n - interval)) ** 2 / PORTS
    # Positive root of (1+c)r² + cr + c−1 = 0 from |1−z|²=1+r+r².
    limit = (sqrt(4 - 3*c*c) - c) / (2 * (1 + c))
    assert abs(limit - passive["conservative_99pct_radius_upper"]) < 1e-12
    print("All coherent contrasts, X/Y/complement banks and passive-calibration limits match", path.name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mutate", action="store_true")
    parser.add_argument("--receipt", type=Path, help="compare with a frozen author receipt")
    args = parser.parse_args()
    same, separated = launch(0), launch(2)
    assert dot(same, same) == 12 and dot(separated, separated) == 48
    assert dot(same, separated) == 0
    native_weight = fixed_stock_identity_weight(same)
    assert native_weight == fixed_stock_identity_weight(separated)
    assert native_weight == Fraction(49, 4608) ** 12
    print("fixed-stock uncompensated identity weight lower bound:", native_weight)
    print("fixed-stock uncompensated disk penalty:", passive_disk())
    signs, counts = matched_signs_once(same, separated)
    reference = full_period_records(same, separated, 6, args.mutate)
    changed = full_period_records(same, separated, 6, True)
    print("cross-return, all-plus / any common minus:", *signs, "nonzero words", counts)
    print("echoed full-sign returns at waits 0 through 6:", *reference)
    print("deterministic interchanges with the same clock:", *changed)
    if not (signs == (Fraction(1, 64), Fraction(29, 384)) and counts == [1, 12] and
            reference[1] == sum(signs) and complete_monotonicity(reference) and
            changed[-1] == 1 and not complete_monotonicity(changed)):
        raise SystemExit("full-sign material return or changed-dynamics gate failed")
    if args.receipt:
        compare_receipt(args.receipt, same, separated, reference, signs, changed)


if __name__ == "__main__":
    main()

