"""Exact three-source test with a rare relay label. Run with -IBS.

Use --table to print all 576 probabilities after the independent erasure.
"""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import prod
import sys

D = F(1, 50)
C, S = F(143, 145), F(24, 145)
M = C * (1 - 2 * D)
V = 2 * F(7, 50) * S
ETA = F(7, 25)
ZERO, ONES = (0,) * 3, (1,) * 3
BITS = tuple(product((0, 1), repeat=3))
SIGNS = tuple(product((1, -1), repeat=3))
RARE, FAIL = "111", "failure"
# The first bit picks the representative of a complementary pair.
PAIRS = [z for z in BITS if z[0] == 0 and z != ZERO]
LABELS = {"000": (ZERO, 0), RARE: (ONES, 0)}
for word in PAIRS:
    for sign in (1, -1):
        LABELS["".join(map(str, word)) + ("+" if sign == 1 else "-")] = word, sign


def complement(z):
    return tuple(1 - bit for bit in z)


def weight(z):
    return prod(D if bit else 1 - D for bit in z)


def projector(b, z, w):
    """Relay matrix entry in the computational basis."""
    u, sign = LABELS[b]
    if not sign:
        return F(z == w == u)
    amps = {u: 1, complement(u): sign}
    return F(amps.get(z, 0) * amps.get(w, 0), 2)


def effect(a, x, z, w):
    """One laboratory's sign effect, row z and column w."""
    if z == w:
        return (1 + a * (-1) ** z * C) / 2
    return a * (-1) ** x * S / 2


def quantum():
    """Born rule on three copies of (7|00>+|11>)/sqrt(50)."""
    assert C * C + S * S == 1 and F(7, 50) ** 2 == D * (1 - D)
    for z, w in product(BITS, repeat=2):
        assert sum(projector(b, z, w) for b in LABELS) == (z == w)
        for b in LABELS:
            assert sum(
                projector(b, z, u) * projector(b, u, w) for u in BITS
            ) == projector(b, z, w)
    terms = {}
    for b in LABELS:
        terms[b] = [
            (z, w, projector(b, z, w) * F(7 ** (6 - sum(z) - sum(w)), 50**3))
            for z, w in product(BITS, repeat=2)
            if projector(b, z, w)
        ]
    return {
        (x, a, b): sum(
            r * prod(effect(*k) for k in zip(a, x, z, w)) for z, w, r in terms[b]
        )
        for x, a, b in product(BITS, SIGNS, LABELS)
    }


def erase(raw, rate):
    table = {k: rate * y for k, y in raw.items()}
    for x, a in product(BITS, SIGNS):
        outer = sum(raw[x, a, b] for b in LABELS)
        assert outer == prod((1 + r * M) / 2 for r in a)
        table[x, a, FAIL] = (1 - rate) * outer
    return table


def shared():
    """Masses for (type triple, initial sign triple, successful label)."""
    mass = {}
    for b, (z, sign) in LABELS.items():
        diag = [(z, weight(z))]
        if sign:
            diag = [(u, weight(u) / 2) for u in (z, complement(z))]
        e = V**3 / 8 if sign else F(0)
        for a in SIGNS:
            cell = sum(
                w * prod((1 + r * (-1) ** i * C) / 2 for r, i in zip(a, u))
                for u, w in diag
            )
            mass[ZERO, a, b] = cell - e / 8
            if prod(a) == sign:
                mass[ONES, a, b] = e / 4
    return mass


def hidden_table(mass, labels):
    assert min(mass.values()) >= 0 and sum(mass.values()) == 1
    out = dict.fromkeys(product(BITS, SIGNS, labels), F(0))
    for (t, r, b), w in mass.items():
        for x in BITS:
            a = tuple(u * (-1) ** (j * k) for u, j, k in zip(r, t, x))
            out[x, a, b] += w
    return out


def success_masses(mass, rate):
    return {k: rate * v for k, v in mass.items()}


def shared_with_erasure(mass, rate):
    out = defaultdict(F, success_masses(mass, rate))
    for (t, r, _), w in mass.items():
        out[t, r, FAIL] += (1 - rate) * w
    return out


def independent_control(mass):
    """The relay allocates success from independent instructions at rate 1/5."""
    p = F(1, 40)
    single = {(0, r): (1 - p + r * M) / 2 for r in (1, -1)}
    single.update({(1, r): p / 2 for r in (1, -1)})
    assert min(single.values()) > 0 and sum(single.values()) == 1
    out = success_masses(mass, F(1, 5))
    for t, r in product(BITS, SIGNS):
        limit = prod(single[k] for k in zip(t, r))
        used = sum(out.get((t, r, b), 0) for b in LABELS)
        assert used <= limit
        out[t, r, FAIL] = limit - used
    return out


def walsh(table, labels):
    frequencies, loads, ignored = {}, defaultdict(F), defaultdict(F)
    for b in labels:
        freq = {sum(table[x, a, b] for a in SIGNS) for x in BITS}
        assert len(freq) == 1
        frequencies[b] = freq.pop()
        corr = {x: sum(prod(a) * table[x, a, b] for a in SIGNS) for x in BITS}
        norm = F(0)
        for t in BITS:
            y = (
                sum((-1) ** sum(i * j for i, j in zip(t, x)) * corr[x] for x in BITS)
                / 8
            )
            norm += abs(y)
            loads[t] += abs(y)
            ignored[t] += y
        assert norm <= frequencies[b]  # STAR, condition (b)
    assert sum(frequencies.values()) == 1
    assert all(ignored[t] == (M**3 if t == ZERO else 0) for t in BITS)
    return frequencies, loads


def witness(table, labels):
    freq, loads = walsh(table, labels)
    assert freq[RARE] == ETA * D**3 and freq[FAIL] == 1 - ETA
    for b, (z, sign) in LABELS.items():
        expected = (weight(z) + weight(complement(z))) / 2 if sign else weight(z)
        assert freq[b] == ETA * expected
    # The full correlations alone pass STAR Theorem 1 with p_i(1)=3/100.
    assert all(loads[t] <= prod(F(3 if j else 97, 100) for j in t) for t in BITS)
    y = freq[RARE]
    for i, setting in product(range(3), (0, 1)):
        plus, means = set(), set()
        for x in BITS:
            if x[i] == setting:
                plus.add(sum(table[x, a, RARE] for a in SIGNS if a[i] == 1))
                means.add(sum(a[i] * table[x, a, b] for a, b in product(SIGNS, labels)))
        assert means == {M} and plus == {freq[RARE] * (1 - C) / 2}
        y -= plus.pop()
    assert M == F(3432, 3625) and V == F(168, 3625)
    assert loads[ONES] == ETA * F(3, 4) * V**3
    assert y == ETA * D**3 * (1 - 3 * (1 - C))
    p, q = F(275, 10000), F(129, 10000)
    assert p**3 < loads[ONES] and q**3 < y
    assert p + 2 * q > 1 - M and 8 * ETA**2 < 1
    return loads[ONES], y


def main():
    raw = quantum()
    mass = shared()
    assert hidden_table(mass, LABELS) == raw
    walsh(raw, LABELS)
    labels = (*LABELS, FAIL)
    table = erase(raw, ETA)
    assert hidden_table(shared_with_erasure(mass, ETA), labels) == table
    assert hidden_table(independent_control(mass), labels) == erase(raw, F(1, 5))
    load, rare = witness(table, labels)
    if sys.argv[1:] == ["--table"]:
        print("x,a,b,probability")
        for (x, a, b), w in sorted(table.items()):
            print(
                "".join(map(str, x)),
                "".join("+" if i == 1 else "-" for i in a),
                b,
                w,
                sep=",",
            )
    else:
        print("Shared randomness verified on all", len(table), "entries.")
        print("Full correlations pass the independent-source test.")
        print("Complete table fails at", ETA, "with L(111) =", load, "and Y =", rare)
        print("Independent complete table reproduced at 1/5.")


if __name__ == "__main__":
    main()
