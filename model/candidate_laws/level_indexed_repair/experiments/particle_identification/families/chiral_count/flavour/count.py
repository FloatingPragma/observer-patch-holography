"""Enumerate the charged field rosters after an observed three-copy lower bound."""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations_with_replacement, product


@dataclass(frozen=True)
class Colour:
    p: int
    q: int

    @property
    def dimension(self):
        return (self.p + 1) * (self.q + 1) * (self.p + self.q + 2) // 2

    @property
    def twice_index(self):
        p, q = self.p, self.q
        return F(self.dimension * (p * p + p * q + q * q + 3 * p + 3 * q), 12)

    @property
    def anomaly(self):
        p, q = self.p, self.q
        return F(self.dimension * (p - q) * (2 * p + q + 3) * (p + 2 * q + 3), 60)


@dataclass(frozen=True)
class Field:
    colour: Colour
    weak: int
    q: int  # 6Y, all fields in left Weyl notation

    def allowed(self):
        return (
            2 * (self.colour.p - self.colour.q) + 3 * (self.weak - 1) + self.q
        ) % 6 == 0

    def traces(self):
        c, w, q = self.colour, self.weak, self.q
        dw = c.dimension * w
        iw = c.dimension * w * (w * w - 1) // 6
        ic = w * c.twice_index
        # 2Iw, 2Ic, 36 Tr(Y²), colour³, weak² q, colour² q, grav q, q³.
        return (iw, ic, dw * q * q, w * c.anomaly, iw * q, ic * q, dw * q, dw * q**3)


def sum_traces(fields):
    return tuple(map(sum, zip(*(f.traces() for f in fields), strict=True)))


ONE, THREE, ANTI, SIXBAR = Colour(0, 0), Colour(1, 0), Colour(0, 1), Colour(0, 2)
Q = Field(THREE, 2, 1)
L = Field(ONE, 2, -3)


def scan():
    # Dimension and Dynkin index increase in each highest weight.
    # A colour rep with p or q >=4 cannot occur even once.
    assert Colour(4, 0).twice_index >= 13 and Colour(0, 4).twice_index >= 13
    colours = [Colour(p, q) for p, q in product(range(4), repeat=2)]
    # w>=4 costs at least 10 times the colour dimension in twice-weak-index
    # units; three nontrivial-colour copies cannot fit. |6Y|>=21 fails 36S<432.
    seed = []
    for c, w, q in product(colours, range(2, 4), range(-20, 21)):
        f = Field(c, w, q)
        if c == ONE or not f.allowed():
            continue
        iw, ic, s, *_ = f.traces()
        if 3 * iw < 13 and 3 * ic < 13 and 3 * s < 432:
            seed.append(f)
    assert set(seed) == {Q, Field(ANTI, 2, -1)}

    # Work in the orientation of Q. Remaining budgets: 2Iw<4, 2Ic<7.
    # Any remaining weak nonsinglet is a doublet; take all colour-weighted
    # multiplicities 0..3 and all allowed hypercharges within the square budget.
    choices = []
    for c, q in product(colours, range(-20, 21)):
        f = Field(c, 2, q)
        if f.allowed() and c.dimension <= 3 and f.traces()[2] < 414:
            choices.append(f)
    weak_sectors = []
    for count in range(4):
        for fs in combinations_with_replacement(choices, count):
            block = (Q, Q, Q, *fs)
            iw, ic, s, _, aw, *_ = sum_traces(block)
            if iw < 13 and ic < 13 and s < 432 and aw == 0:
                weak_sectors.append(block)
    assert all(all(f.colour == ONE for f in block[3:]) for block in weak_sectors)

    # Colour singlets of weak isospin zero are added last. Every other weak
    # singlet costs at least one unit of twice-colour-index.
    candidates = [c for c in colours if c != ONE and c.twice_index < 7]
    coloured = []
    for count in range(7):
        for reps in combinations_with_replacement(candidates, count):
            if (
                sum(c.anomaly for c in reps) == -6
                and sum(c.twice_index for c in reps) < 7
            ):
                coloured.append(reps)
    assert {frozenset(Counter(r).items()) for r in coloured} == {
        frozenset({ANTI: 6}.items()),
        frozenset({SIXBAR: 1, THREE: 1}.items()),
    }

    def assign_y(reps, max_cost):
        if not reps:
            yield ()
            return
        c = reps[0]
        count = reps.count(c)
        values = [
            q
            for q in range(-20, 21)
            if Field(c, 1, q).allowed() and c.dimension * q * q < max_cost
        ]
        for ys in combinations_with_replacement(values, count):
            spent = c.dimension * sum(q * q for q in ys)
            if spent < max_cost:
                for rest in assign_y(reps[count:], max_cost - spent):
                    yield tuple(Field(c, 1, q) for q in ys) + rest

    spectra = set()
    for weak, reps in product(weak_sectors, coloured):
        for colours_y in assign_y(reps, 432 - sum_traces(weak)[2]):
            block = (*weak, *colours_y)
            _, _, s, _, _, ac, grav, cubic = sum_traces(block)
            if ac:
                continue
            # Remaining charged singlets have integer nonzero Y. At most
            # floor((431-s)/36) fit. Neutral singlets do not affect any trace.
            budget = (431 - s) // 36
            charges = [v for v in (-3, -2, -1, 1, 2, 3) if v * v <= budget]
            for size in range(budget + 1):
                for ss in combinations_with_replacement(charges, size):
                    if sum(v * v for v in ss) > budget or 6 * sum(ss) + grav:
                        continue
                    if 216 * sum(v**3 for v in ss) + cubic:
                        continue
                    roster = (*block, *(Field(ONE, 1, 6 * v) for v in ss))
                    key = tuple(
                        sorted((f.colour.p, f.colour.q, f.weak, f.q) for f in roster)
                    )
                    spectra.add(key)
    return spectra


def main():
    ordinary = 3 * (Q, L, Field(ANTI, 1, -4), Field(ANTI, 1, 2), Field(ONE, 1, 6))
    rival = (Q, Q, Q, L, L, L, Field(SIXBAR, 1, -2), Field(THREE, 1, 4))
    pair = (Field(ONE, 1, -6), Field(ONE, 1, 6))
    expected = [ordinary, *(rival + n * pair for n in range(4))]
    spectra = scan()
    for fields in expected:
        key = tuple(sorted((f.colour.p, f.colour.q, f.weak, f.q) for f in fields))
        assert key in spectra
        iw, ic, s, *anomalies = sum_traces(fields)
        assert not any(anomalies)
        assert sum(f.colour.dimension for f in fields if f.weak == 2) % 2 == 0
        print(
            "ordinary" if fields == ordinary else "sextet",
            "Iw,Ic,S =",
            iw / 2,
            ic / 2,
            F(s, 36),
        )
    assert len(spectra) == len(expected) == 5


if __name__ == "__main__":
    assert __debug__
    main()
