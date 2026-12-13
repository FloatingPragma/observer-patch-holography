"""Distinguish angular copies of the charged line by coherent strict services."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
import json
from math import comb, factorial, log, prod, sqrt

import numpy as np

from model.candidate_laws.reciprocal_seam.electric import repair_terms, swap_term
from . import weak_zero as z

SEED = 79044661258033
SHOTS = 2**56
V, U, L, D = 0, 4, 5, 6
SLOTS = 12*11


def inventory(d):
    return {V: d-1, U: 6-d, L: 7-d, D: d}


def tails(word, counts):
    used = Counter(word)
    return {letter: n-used[letter] for letter, n in counts.items()}


def patterns(counts):
    """The test pair difference uses four named positions and eight summed positions."""
    for y in product(counts, repeat=4):
        left = tails(y, counts)
        if min(left.values()) >= 0:
            yield y, factorial(8)//prod(factorial(n) for n in left.values())


def pair(y, x, zed):
    """Evaluate the pair amplitude w02 − w03 − w12 + w13 on two label classes."""
    def match(i, j):
        return int((y[i], y[j]) in ((x, zed), (zed, x)))
    return match(0, 2)-match(0, 3)-match(1, 2)+match(1, 3)


def g(y):
    return pair(y, D, L)


def j(y):
    return 9*pair(y, D, D)+5*g(y)


def service(y):
    return 2*pair(y, L, L)-pair(y, U, L)


def other(y):
    b = 2*pair(y, U, D)-pair(y, L, D)
    return 9*b-5*service(y)


def locations(y, letter, left):
    """Location 4 represents any unobserved position, with its multiplicity."""
    return [(i, 1) for i in range(4) if y[i] == letter]+[(4, left[letter])]


def histories(y, final_d, column):
    """Reverse a U,L output to its possible D,V inputs, splitting the two currents."""
    left = tails(y, inventory(final_d))
    plus, quiet = 0, 0
    for i, n in locations(y, U, left):
        for k, m in locations(y, L, left):
            word = list(y)+[V]
            word[i], word[k] = D, V
            plus += n*m*column(tuple(word[:4]))
            word[i], word[k] = V, D
            quiet += n*m*column(tuple(word[:4]))
    return plus, quiet


@cache
def last(y):
    x, y0 = histories(y, 4, other)
    return x-y0


# Doubles, spectator exchange reading, pair column.
COLUMNS = {"G": (6, 11, g), "J": (6, 20, j), "S": (5, 0, service),
           "T": (5, 9, other), "R": (4, 0, last)}


def norm(d, column):
    return sum(weight*column(y)**2 for y, weight in patterns(inventory(d)))


def strengths(name):
    """Squared norms before the common 1/(132 sqrt(2)) amplitude factor."""
    d, _, column = COLUMNS[name]
    total = norm(d, column)
    together, marked = 0, 0
    for y, weight in patterns(inventory(d-1)):
        x, y0 = histories(y, d-1, column)
        together += weight*(x-y0)**2
        marked += weight*(x*x+y0*y0)
    return Fraction(together, total), Fraction(marked, total)


def neutral(name):
    """Sum the single-slot returns onto a neutral partner, then check its label."""
    d, _, column = COLUMNS[name]
    counts = inventory(d)
    counts[U] += 1
    counts[L] -= 1
    flip = {D: D, V: V, U: L, L: U}
    total = 0
    for y, weight in patterns(counts):
        response = 0
        for i, n in locations(y, U, tails(y, counts)):
            word = list(y)+[V]
            word[i] = L
            response += n*column(tuple(word[:4]))
        if response != (-1)**(6-d)*column(tuple(flip[k] for k in y)):
            raise ArithmeticError("Wrong neutral response")
        total += weight*response**2
    return total/(12**2*norm(d, column))


def contact():
    """Present j to B's spare vacancy, service i, restore j and the reserve."""
    z.p.check_opening()
    if (8, 1553752667, 10) not in z.CONTACTS:
        raise ValueError("Check probe")
    terms = repair_terms(D, V, -6)
    if len(terms) != 4:
        raise ValueError("Changed strict comparison")
    for term in terms:
        back = swap_term(V, term.right, term.flux)
        if ((term.left, back.left) not in ((U, L), (L, U))
                or float(term.amplitude) != (.5 if term.left == U else -.5)
                or (back.right, back.flux) != (V, -6)):
            raise ValueError("Check restored service")
    neutral = swap_term(L, U, -9)
    if (neutral.left, neutral.right, neutral.flux) != (U, L, -6):
        raise ValueError("Check neutral partner")


def births():
    """One service against H, uniform direction flag, two specific D readings."""
    h2, c, _ = z.w.chamber()
    p = (c-(h2@c-10*c)/sqrt(10))/60
    edge = z.w.PAIRS.index((0, 1))
    first = p[edge, edge]/(2*12**2*comb(12, 6))
    # On a zero-row-sum pair column the DD tag is (J-5G)/9.
    return {label: float(first*factor*norm(6, column)/(81*4))
            for label, factor, column in (("G", 25, g), ("J", 1, j))}


def rates():
    out = {}
    for label, (d, tag, _) in COLUMNS.items():
        coherent, marked = strengths(label)
        out[label] = dict(d=d, spectator=tag, strength=float(coherent), neutral=neutral(label),
                          service=float(coherent)/(2*SLOTS**2),
                          current_mark=float(marked)/(2*SLOTS**2),
                          slot_mark=d*(d-1)/SLOTS**2)
    return out


def run():
    contact()
    rng = np.random.default_rng(SEED)
    prepared = births()
    rates_by_label = rates()
    rate, vector, _ = z.launch("prepared")
    direct = float(rate*np.vdot(vector, vector).real)
    # Independent banks start with the prepared zero blank, including all refusals.
    total = {**prepared, "S": direct}
    for parent, child in (("J", "T"), ("T", "R")):
        total[child] = total[parent]*rates_by_label[parent]["service"]
    rows = {}
    for label, record in rates_by_label.items():
        settings = {}
        for mode, chance in (("coherent", record["service"]),
                             ("current", record["current_mark"]),
                             ("slot", record["slot_mark"]), ("neutral", record["neutral"])):
            n = int(rng.binomial(SHOTS, total[label]))
            hits = int(rng.binomial(n, chance))
            settings[mode] = dict(ready=n, hits=hits,
                                  radius=sqrt(log(128/.01)/(2*n))+1e-10)
        rows[label] = dict(**record, preparation=total[label], banks=settings)
    # The other route to S starts with G. The same service against H sets the field.
    first = int(rng.binomial(SHOTS, prepared["G"]))
    second = int(rng.binomial(first, rates_by_label["G"]["service"]))
    return dict(seed=SEED, trials=SHOTS, rows=rows, alternate=[first, second])


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
