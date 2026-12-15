"""First free opening of two screened groups. Count neutral and tag misses."""

from itertools import combinations, product
import json
from math import hypot, pi, sin
from pathlib import Path

from . import neutral_reach as n

OUT = Path(__file__).with_suffix(".json")
G = pi / 4
UNIT = 10**10
MOUTHS = ((60, 69), (29, 161), (52, 320))
U = {"N": (254, 255), "P": (254, 255, 256)}


def transfer(q):
    w = hypot(G, q * q / 216)
    return (G * sin(w) / w) ** 2


def words(side, exposed, k):
    """Charge placements with equal positive coefficients. C stands for a rank."""
    assert side == "N" or exposed == 2
    if exposed == 0:
        left = right = ("CLCC", "CCLC")
    else:
        left = ("CLC.C",) if side == "N" else ("CC.C",)
        right = ("C.LCC",) if exposed == 2 else ("CLCC",)
    for a, b, ups in product(left, right, combinations(U[side], len(U[side]) - 1)):
        w = ["."] * 456
        w[k + 1 - len(a) : k + 1 + len(b)] = a + b
        for i in ups:
            w[i] = "U"
        yield "".join(w)


def second_price(word, side, slots):
    """No B link joins two distinct layouts of an arm after A."""
    q = -3 if side == "P" else 0
    odd = 0
    field = rank = 0
    for k, t in enumerate(slots):
        a, b = word[k : k + 2]
        rank += a == "C"
        q += {"C": 1, "L": -3, "U": 0, ".": 0}[a]
        field += q * q
        if t == 2:
            if a != b:
                odd += 0.5
            elif a == "C":
                odd += 1 / 3 if rank == 3 else 1
    return field / 108 + (pi / 2) * odd


def arm(side, exposed, k, slots):
    p = transfer(1)
    bill = 0
    variants = list(words(side, exposed, k))
    for w in variants:
        for move in product((0, 1), repeat=exposed):
            y = list(w)
            for go, j in zip(move, [k - 1, k + 1]):
                if go:
                    y[j], y[j + 1] = y[j + 1], y[j]
            weight = p ** sum(move) * (1 - p) ** (exposed - sum(move))
            bill += weight * second_price("".join(y), side, slots) / len(variants)
    baseline = 12 if side == "N" else 11 + 9 * (k - 3)
    return dict(
        price_A=baseline / 108 + (G + 1 / 108) * exposed,
        gap_A=1 - (1 - p) ** exposed,
        double_A=p**2 if exposed == 2 else 0,
        price_B=bill,
        tags_B=1 - 4 / 9 * (1 - p) ** exposed if exposed else 1,
        gap_B=exposed * p * (1 - p) ** exposed + (p**2 if exposed == 2 else 0),
    )


def report():
    holders, slots = n.chart()
    readings = {}
    for side in "NP":
        readings[side] = []
        for j in range(2):
            mix = [(0, 1 / 16), (1, 15 / 16)] if side == "N" else [(2, 1)]
            values = [arm(side, a, MOUTHS[a][j], slots) for a, _ in mix]
            readings[side].append(
                {
                    key: round(UNIT * sum(w * v[key] for (_, w), v in zip(mix, values)))
                    for key in values[0]
                }
            )
    return dict(
        manifest=json.loads(n.f.OUT.read_bytes())["manifest"],
        unit=UNIT,
        mouths=[
            [k, holders[k], holders[k + 1], int(slots[k])]
            for pair in MOUTHS
            for k in pair
        ],
        transfer=[round(UNIT * transfer(q)) for q in (1, 3)],
        readings=readings,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
