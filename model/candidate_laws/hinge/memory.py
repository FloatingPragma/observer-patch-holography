"""The signed check: how one reported sign changes the next predictions.

Every home has three sharp questions X, Y and Z. A comparison is a product of
such questions over several homes. The memory holds a signed integer count
n(Q) for every comparison Q, starting from n(I) = 1 with all others zero.

A check A asks one question at one home (k = 1) or the product of two facing
questions at the two homes of a side (k = 2). With reported sign w = +1 or -1
every count changes at once:

    Q compatible with A:    n(Q) -> (k*k + 1) n(Q) + 2 k w n(AQ)
    Q conflicting with A:   n(Q) -> (k*k - 1) n(Q)

and the sign w is reported with probability n_w(I) / (n_+(I) + n_-(I)).
For k = 1 a conflicting count drops to zero and an immediate repeat is
certain. For k = 2 the multipliers are 5, 4 and 3: a repeat is likely and a
conflicting prediction keeps three fifths of its strength.

Two comparisons are compatible when they disagree at an even number of homes,
counting a home where both ask and ask different questions. The product AQ
carries the sign of the oriented product: XY = Z, YZ = X, ZX = Y cost a
quarter turn each, and the quarter turns of a compatible pair add up to a
sign.

This update is supplied. It is the rule of a quantum measurement with
operator k + wA, written on expectation values. Hinge proposes it as the
memory rule of a repair; nothing here derives it from the settlement.
"""

from fractions import Fraction

AXES = "IXYZ"
# Product of two questions at one home: (result, quarter turns).
_TIMES = {
    ("I", "I"): ("I", 0), ("I", "X"): ("X", 0), ("I", "Y"): ("Y", 0), ("I", "Z"): ("Z", 0),
    ("X", "I"): ("X", 0), ("Y", "I"): ("Y", 0), ("Z", "I"): ("Z", 0),
    ("X", "X"): ("I", 0), ("Y", "Y"): ("I", 0), ("Z", "Z"): ("I", 0),
    ("X", "Y"): ("Z", 1), ("Y", "Z"): ("X", 1), ("Z", "X"): ("Y", 1),
    ("Y", "X"): ("Z", 3), ("Z", "Y"): ("X", 3), ("X", "Z"): ("Y", 3),
}


def comparison(homes, **questions):
    """comparison(5, h0="X", h3="Z") is the product of X at home 0 and Z at home 3."""
    word = ["I"] * homes
    for name, axis in questions.items():
        word[int(name[1:])] = axis
    return "".join(word)


def compatible(a, q):
    return sum(x != "I" and y != "I" and x != y for x, y in zip(a, q)) % 2 == 0


def product(a, q):
    """The comparison AQ and its sign, for a compatible pair."""
    turns, word = 0, []
    for x, y in zip(a, q):
        z, t = _TIMES[x, y]
        word.append(z)
        turns += t
    assert turns % 2 == 0
    return "".join(word), 1 if turns % 4 == 0 else -1


def blank(homes):
    return {"I" * homes: 1}


def check(counts, a, w):
    """The counts after check a reports the sign w."""
    k = sum(x != "I" for x in a)
    assert k in (1, 2) and w in (1, -1)
    new = {}
    names = set(counts)
    names |= {product(a, q)[0] for q in counts if compatible(a, q)}
    for q in names:
        if compatible(a, q):
            aq, sign = product(a, q)
            value = (k * k + 1) * counts.get(q, 0) + 2 * k * w * sign * counts.get(aq, 0)
        else:
            value = (k * k - 1) * counts.get(q, 0)
        if value:
            new[q] = value
    return new


def chance(counts, a, w=1):
    """Probability that check a reports the sign w."""
    identity = "I" * len(a)
    plus, minus = (check(counts, a, s).get(identity, 0) for s in (1, -1))
    return Fraction(plus if w == 1 else minus, plus + minus)


def reading(counts, q):
    """The predicted mean sign of comparison q."""
    return Fraction(counts.get(q, 0), counts["I" * len(q)])
