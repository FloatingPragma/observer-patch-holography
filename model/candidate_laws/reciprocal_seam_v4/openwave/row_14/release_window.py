"""A three-occupancy decision for the two released right triples."""

from itertools import combinations, product
import json
from pathlib import Path

from flint import arb, ctx

OUT = Path(__file__).with_suffix(".json")
ORIGIN = OUT.parent.parent / "row_13" / "gap_witness.json"
SITES = (0, 3, 6)
STARTS = ("..WCC..", "..CWC..", "..CCW..")
SLOTS = (3, 1, 2, 1, 2, 3)


def reachable(start):
    words = {start}
    for t in (1, 2, 3):
        for j, k in enumerate(SLOTS):
            if k == t:
                words |= {w[:j] + w[j : j + 2][::-1] + w[j + 2 :] for w in words}
    return words


def price(w, weak):
    charges = [{"W": weak, "C": 1, ".": 0}[letter] for letter in w]
    return sum(sum(charges[i:]) ** 2 for i in range(1, 7))


def paired(w, weak):
    return (price(w, weak) + price(w[::-1], weak) - 6 * (2 + weak) ** 2) // 2


def transfer(d):
    g = arb.pi() / 4
    h = (g * g + (arb(d) / 216) ** 2).sqrt()
    return (g * h.sin() / h) ** 2


def floor_rate(weak):
    # After the internal 354-355 turn, left and right must transfer twice
    # and the central stock must stay on 354 at B.
    e = -2 - weak
    rates = []
    for a, m, b in ((weak, 1, 1), (1, weak, 1), (1, 1, weak)):
        left = transfer((e + a) ** 2 - e**2)
        centre = transfer((e + a + m) ** 2 - (e + a) ** 2)
        right = transfer(b * b)
        rates.append(left**2 * right**2 * (1 - centre))
    return min(int((p * 10**9).floor().unique_fmpz()) for p in rates)


def tag_bound(pilots, scale):
    a, b, x, y = (arb(z) / scale for z in pilots)
    h = (a + b) / 2
    small = h - ((a - h) ** 2 + (x - h) ** 2 + (y - h) ** 2).sqrt()
    return int(((small - arb("4e-8")) * 10**6).floor().unique_fmpz())


def pairs():
    return [(start, end) for start in STARTS for end in sorted(reachable(start))]


def occupancy(end, sites):
    return tuple(end[i] != "." for i in sites)


def debit_support(data, sites, pattern):
    return [
        {price(y, q) - price(x, q) for x, y in data if occupancy(y, sites) == pattern}
        for q in (-3, 0)
    ]


def fewer(data):
    valid = 0
    for n in range(3):
        for sites in combinations(range(7), n):
            for pattern in product((False, True), repeat=n):
                left, right = debit_support(data, sites, pattern)
                if left or right:
                    assert left & right
                    valid += 1
    return valid


def receipt():
    raw = json.loads(ORIGIN.read_bytes())
    data = pairs()
    report = dict(
        manifest=raw["manifest"],
        holders=[raw["right_351_to_357"][i] for i in SITES],
        reachable_pairs=len(data),
        shorter_shared_patterns=fewer(data),
    )
    signature = debit_support(data, SITES, (True, True, True))
    assert min(abs(i - j) for i, j in product(*signature)) == 2
    with ctx.workdps(45):
        for side, weak, loss in zip("NP", (-3, 0), signature, strict=True):
            gate = tag_bound(raw[side]["guarded_right_even"], raw["scale"])
            hit = floor_rate(weak)
            branches = {
                x[2:5] + "-" + y[::3]: [
                    price(y, weak) - price(x, weak),
                    paired(y, weak) - paired(x, weak),
                ]
                for x, y in data
                if all(occupancy(y, SITES))
            }
            report[side] = dict(
                bank_loss=sorted(loss),
                right_tag_per_million=gate,
                hit_per_tag_billion=hit,
                hit_per_launch_million=gate * hit // 10**9,
                loss_and_internal=branches,
            )
    return report


if __name__ == "__main__":
    print(json.dumps(receipt(), indent=2))
