"""Can a change of prepared stocks alone tilt the matched comparison?"""

from collections import Counter
from fractions import Fraction as Q
from math import gcd

from .instrument import (
    CHARGE,
    load,
    openings,
    pilot,
    regional_input,
    require,
    star_energy,
    swap_term,
)


def costs(label):
    """Read two private bonds, and the additional contact against a fair weak neighbour."""
    pair = pilot(label)
    closed = pair[0] + pair[1]
    spare = closed
    for neighbour in (4, 5):
        w = swap_term(label, neighbour)
        odd = Q(int((w.left, w.right, w.flux) != (label, neighbour, 0)), 2)
        spare += (8 * (load(label) - load(neighbour)) ** 2 + odd) / 2
    return closed, spare


def prior(a, b):
    """All charge-preserving tilts, up to redistributions within the color triplet."""
    return (a, 0, 0, 0, -a, -b, b)


def independent_tilt():
    columns = []
    for direction in (prior(1, 0), prior(0, 1)):
        columns.append(
            [
                sum(q * w for q, w in zip(direction, row, strict=True))
                for row in zip(*(costs(j) for j in range(7)))
            ]
        )
    (d0, s0), (d1, s1) = columns
    # D(B)=0 and S(C)=0 imply B∝(d1,-d0), C∝(s1,-s0).
    # S(B)+D(C)=0 then determines their relative scale.
    require(d0 * s1 - d1 * s0 != 0, "Tilt not identified")
    raw = [4 * t for t in (d1, -d0, s1, -s0)]
    require(all(int(v) == v for v in raw), "Unresolved quarter")
    divisor = gcd(*map(int, raw))
    a, b, c, d = [int(v) // divisor for v in raw]
    require((a, b, c, d) == (64, -68, 97, -101), "Different transfer")
    return prior(a, b), prior(c, d)


def ticket(center, peers, outer, k, word):
    rows = star_energy(*regional_input(center, peers, outer, k, word))
    data = tuple(sum(col) for col in zip(*rows))
    return data[0] + data[1] + data[2] / 18


def transfer(center, peers, outer, masks):
    """Multiplicity-weighted enumeration. Detector and herald fixed before changing either prior."""
    B, C = independent_tilt()
    banks = []
    for k in range(3):
        banks.append({w: ticket(center, peers, outer, k, w) for w in openings(k)})
    ordinary = [sum(book.values()) / len(book) for book in banks]
    step = 2 * max(abs(x) for x in B + C)
    total = 7 * step
    require(step == 202 and ordinary[0] - ordinary[1] == Q(965, 84), "Ordinary energy")
    zero = Counter(CHARGE)
    experiments = []
    for sign in (-1, 0, 1):
        ranks = []
        for direction in (B, C):
            cnt = [step + sign * d for d in direction]
            require(min(cnt) > 0 and sum(cnt) == total, "Ineligible ticket")
            charges = Counter()
            for j, w in enumerate(cnt):
                charges[CHARGE[j]] += w
            require(charges == {j: w * step for j, w in zero.items()}, "Moved a charge")
            ranks.append(cnt)
        accepted = []
        for k, book in enumerate(banks):
            votes = {w: ranks[0][w[1]] * ranks[1][w[2]] for w in book}
            n = sum(votes.values())
            accepted.append(n)
            require(
                sum(w * book[word] for word, w in votes.items()) == n * ordinary[k],
                "Direct within-mask energy contamination",
            )
            # The complete conditional law of both initial guard charges stays fixed.
            by_charge = Counter()
            for (_, b, c), w in votes.items():
                by_charge[CHARGE[b], CHARGE[c]] += Q(w, n)
            require(
                by_charge
                == {
                    t: Q(v, len(book))
                    for t, v in Counter(
                        (CHARGE[b], CHARGE[c]) for _, b, c in book
                    ).items()
                },
                "Changed joint charge",
            )
        n = sum(accepted)
        fraction = Q(accepted[0], n)
        E = sum(v * y for v, y in zip(accepted, ordinary, strict=True)) / n
        area = Q(
            sum(
                v * m["area_in_pilot_units"]
                for v, m in zip(accepted, masks, strict=True)
            ),
            n,
        )
        require(
            area + fraction == 2
            and fraction == Q(step + 64 * sign, 2 * total + step + 64 * sign),
            "Measured optical transfer",
        )
        experiments.append(
            dict(
                sign=sign,
                accepted=accepted,
                conditional_fraction=str(fraction),
                regional_energy=str(E),
                aperture_hexagons=str(area),
            )
        )
    # The same neutral pair of labels may be changed on the parked B alone
    # with all charges and enrollments fixed. The optical area stays the same.
    differences = {banks[1][0, 0, j] - banks[1][0, 4, j] for j in range(7)}
    require(differences == {17}, "Failed fixed-mask energy control")
    return dict(
        B=B,
        C=C,
        baseline_per_letter=step,
        trials_per_mask=total**2,
        ordinary_mask_energies=list(map(str, ordinary)),
        runs=experiments,
        parked_B_energy_change=17,
    )
