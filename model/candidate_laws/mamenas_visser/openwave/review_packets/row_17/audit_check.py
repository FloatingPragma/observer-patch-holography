"""Independent OW-17 audit. Uses the Python standard library and no author code."""

import argparse
import json
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import cos, pi, sin, sqrt
from pathlib import Path


def separation(red, blue, size):
    distance = abs(red // 2 - blue // 2)
    return min(distance, size // 2 - distance)


def signed_out(wave, a, b, sign):
    """Integer numerator of twice the sharp SWAP-sign output."""
    def exchange(site):
        return b if site == a else a if site == b else site

    out = defaultdict(int)
    for (red, blue), amplitude in wave.items():
        out[red, blue] += amplitude
        out[exchange(red), exchange(blue)] += sign * amplitude
    return {word: amplitude for word, amplitude in out.items() if amplitude}


def compact_source():
    wave = {}
    for j in range(6):
        wave[2*j, 2*j+1] = wave[2*j+1, 2*j] = (-1)**j
    return wave


def complete_sign_tree():
    wave = compact_source()
    edges = [(a, (a+1) % 12) for parity in (1, 0) for a in range(parity, 12, 2)]
    total = [0] * 4
    plus = [0] * 4

    def visit(level, state, only_plus):
        if level == len(edges):
            for (red, blue), amplitude in state.items():
                g = separation(red, blue, 12)
                total[g] += amplitude**2
                if only_plus:
                    plus[g] += amplitude**2
            return
        a, b = edges[level]
        for sign in (1, -1):
            post = signed_out(state, a, b, sign)
            if post:
                visit(level+1, post, only_plus and sign == 1)

    visit(0, wave, True)
    norm = 12 * 4**len(edges)
    return tuple(Fraction(x, norm) for x in total), tuple(Fraction(x, norm) for x in plus)


def matching(word, size, parity, probability):
    """Only the two edges incident on the occupied sites can change their addresses."""
    a, b = word
    other_a = (a + (1 if a % 2 == parity else -1)) % size
    other_b = (b + (1 if b % 2 == parity else -1)) % size
    if other_a == b:
        return {word: Fraction(1)}
    row = defaultdict(Fraction)
    for left, right in product((False, True), repeat=2):
        weight = (probability if left else 1-probability) * (probability if right else 1-probability)
        if weight:
            target = tuple(sorted((other_a if left else a, other_b if right else b)))
            row[target] += weight
    return row


def core_row(size, initial_gap, swap_probability):
    sites = [s for s in combinations(range(size), 2) if separation(*s, size) == initial_gap]
    row = [Fraction(0), Fraction(0), Fraction(0)]
    for site in sites:
        for target, weight in matching(site, size, 1, swap_probability).items():
            row[min(separation(*target, size), 2)] += weight / len(sites)
    return row


def microstate_mean(rows, core):
    """Solve the hitting-time equation on all 30 or 60 individual core words."""
    augmented = [[Fraction(w == v) - rows[w].get(v, 0) for v in core] + [Fraction(1)] for w in core]
    for j, pivot in enumerate(augmented):
        divisor = pivot[j]
        augmented[j] = [x/divisor for x in pivot]
        for i, row in enumerate(augmented):
            if i != j and row[j]:
                augmented[i] = [x-row[j]*y for x, y in zip(row, augmented[j])]
    return augmented[core.index((0, 1))][-1]


def microstate_run(size, probability):
    """Keep every address through successive observations, including within each dimer."""
    words = list(combinations(range(size), 2))
    gap = {w: separation(*w, size) for w in words}
    core = [w for w in words if gap[w] < 2]
    rows = {}
    for w in words:
        row = defaultdict(Fraction)
        for middle, first in matching(w, size, 1, probability).items():
            for end, second in matching(middle, size, 0, probability).items():
                row[end] += first * second
        assert sum(row.values()) == 1
        rows[w] = row
    gap_rows = []
    for i in range(max(gap.values()) + 1):
        src = [w for w in words if gap[w] == i]
        result = [Fraction(0)] * (max(gap.values()) + 1)
        for w in src:
            for end, weight in rows[w].items():
                result[gap[end]] += weight / len(src)
        gap_rows.append([str(x) for x in result])

    live = {(0, 1): Fraction(1)}
    hits = []
    for _ in range(6):
        continuing = defaultdict(Fraction)
        hit = Fraction(0)
        for w, weight in live.items():
            for end, step in rows[w].items():
                if gap[end] < 2:
                    continuing[end] += step * weight
                else:
                    hit += step * weight
        hits.append(hit)
        live = continuing
    returned = sum(p*sum(q for end, q in rows[w].items() if gap[end] < 2)
                   for w, p in rows[(0, 1)].items() if gap[w] >= 2)
    return {
        "first_exit_cycles_1_to_6": list(map(str, hits)),
        "still_inside_at_6": str(sum(live.values())),
        "exit_after_one_then_back_inside_at_two": str(returned),
        "single_sweep_gap_rows_from_uniform_launch": gap_rows,
        "mean_cycles_from_compact": str(microstate_mean(rows, core)) if probability else "infinite",
    }


def rotation():
    """Rodrigues' formula for the first native seam, physical labels 1 and 5."""
    phi = (1+sqrt(5))/2
    u, v = (1, phi, 0), (phi, 0, 1)
    cross = tuple(u[(i+1)%3]*v[(i+2)%3] - u[(i+2)%3]*v[(i+1)%3] for i in range(3))
    vector = [-pi/5 * (sqrt(2)*(a+b)/4+c/4) for a, b, c in zip(u, v, cross)]
    theta = sqrt(sum(x*x for x in vector))
    x, y, z = direction = [x/theta for x in vector]
    hat = ((0, -z, y), (z, 0, -x), (-y, x, 0))
    return [[cos(theta)*(i==j) + (1-cos(theta))*direction[i]*direction[j]
             + sin(theta)*hat[i][j] for j in range(3)] for i in range(3)]


def native_first_wrong_census():
    """Apply the booked turn to the actual two operands of the negative first sign."""
    minus = signed_out(compact_source(), 1, 2, -1)
    R = rotation()
    post = defaultdict(float)
    for (red, blue), amplitude in minus.items():
        word = [2 if i == blue else int(i == red) for i in range(12)]
        for a, b in product(range(3), repeat=2):
            key = (*word[:1], a, b, *word[3:])
            post[key] += amplitude * R[a][word[1]] * R[b][word[2]]
    before_booking = 48  # twelve launch amplitudes and the squared projector denominator
    assert abs(sum(a*a for a in post.values())/before_booking - 1/6) < 1e-13
    wrong = sum(a*a for w, a in post.items() if w.count(1) != 1 or w.count(2) != 1)
    # The separate like stocks have single-site populations 5/6, 1/12 and 1/12.
    purity = Fraction(5, 6)**2 + 2*Fraction(1, 12)**2
    both_like_negative = ((1-purity)/2)**2
    return wrong / before_booking * (1-both_like_negative)


def main(receipt_path=None):
    F = Fraction
    all_signs, only_plus = complete_sign_tree()
    assert all_signs == (F(1,4), F(1,2), F(1,4), 0)
    assert only_plus == (F(1,16), 0, F(1,64), 0)
    censored_first_exit = only_plus[2] / (1-only_plus[0])
    assert censored_first_exit == F(1,60)
    for size in (10, 12, 24, 48):
        a, b, exit0 = core_row(size, 0, F(1,2))
        c, d, exit1 = core_row(size, 1, F(1,2))
        assert (a, b, exit0) == (F(1,4), F(1,2), F(1,4))
        assert (c, d, exit1) == (F(1,8), F(9,16), F(5,16))
    mean = (1-d+b) / ((1-a)*(1-d)-b*c)
    assert mean == F(60,17)
    outside_by_two = 1 - a*(a+b) - b*(c+d)
    interval_two = core_row(12, 2, F(1,2))
    returned_by_two = exit0 * (interval_two[0]+interval_two[1])
    assert (outside_by_two, returned_by_two) == (F(15,32), F(5,64))
    assert outside_by_two-returned_by_two == F(25,64)
    supplied = json.loads(receipt_path.read_text()) if receipt_path else None
    for name, size in (("cell", 12), ("20_cells", 24)):
        for arm, p in (("both_signs", F(1,2)), ("partly_resolving", F(1,4)), ("fresh_stock", F(0))):
            prediction = microstate_run(size, p)
            if supplied is not None:
                assert all(supplied[name][arm][k] == v for k, v in prediction.items()), (name, arm)
            if arm == "partly_resolving":
                assert prediction["first_exit_cycles_1_to_6"][:2] == ["1/16", "225/2048"]
                assert prediction["exit_after_one_then_back_inside_at_two"] == "81/4096"
                assert prediction["mean_cycles_from_compact"] == "1740/229"
    leak = native_first_wrong_census()
    assert abs(leak - 0.0931846133121309) < 1e-13
    print(f"All-sign first exit {all_signs[2]}, mean {mean} cycles. Before refusal {censored_first_exit}.")
    print(f"Ever exterior through second cycle {outside_by_two}, already returned {returned_by_two}.")
    print(f"Weak-parity first exits 1/16, 225/2048 and mean 1740/229. Raw-turn census failure {leak:.12f}.")
    if receipt_path:
        print("Every single-sweep gap row, first-exit bin, residual, two-cycle return and mean agrees.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--receipt", type=Path, help="compare all address-based predictions to this JSON receipt")
    main(parser.parse_args().receipt)
