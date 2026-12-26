"""Exact Janus Scatter predictions for the first six incoming collections."""

from collections import defaultdict
from fractions import Fraction

from ..janus import network


def _cross(level):
    """The other end of directed contact 3*home + slot."""
    if level not in (0, 1):
        raise ValueError("Expected the 20- or 80-home chart")
    near = network.levels()[level][0].across.tolist()
    return [3*j + near[j].index(h) for h, row in enumerate(near) for j in row]


def _rules(cross, inverse):
    """Twice a new sign in old signs, or twice an old sign in new ones."""
    rules = []
    for edge, peer in enumerate(cross):
        # The inverse first finds the peer who scattered this sign, then
        # undoes that scatter. The forward rule reads the three senders.
        h, k = divmod(peer if inverse else edge, 3)
        slots = [3*h + (k+i) % 3 for i in range(3)]
        if inverse:
            center, left, right = (1 << j for j in slots)
        else:
            center, right, left = (1 << cross[j] for j in slots)
        rules.append(((left, 1), (right, 1), (center | left, 1), (center | right, -1)))
    return rules


def _expand(edge, rules, steps):
    """Walsh coefficients on successive cuts, all sharing a power-of-two divisor."""
    terms, divisor = {1 << edge: 1}, 1
    yield terms, divisor
    for _ in range(steps):
        degree = max(mask.bit_count() for mask in terms)
        output = defaultdict(int)
        for mask, weight in terms.items():
            # Each variable contributes a factor 1/2. Bring lower degrees
            # to the same denominator. Squaring a sign deletes it by XOR.
            factors = {0: weight << (degree-mask.bit_count())}
            while mask:
                bit = mask & -mask
                mask ^= bit
                rule = rules[bit.bit_length()-1]
                updated = defaultdict(int)
                for key, value in factors.items():
                    for part, sign in rule:
                        updated[key ^ part] += sign*value
                factors = updated
            for key, value in factors.items():
                output[key] += value
        terms = {key: value for key, value in output.items() if value}
        divisor <<= degree
        yield terms, divisor


def table(level):
    """E[opening y * arriving sign] by home, send slot, receive slot, receipt."""
    cross = _cross(level)
    forward, inverse = _rules(cross, False), _rules(cross, True)
    result = {}
    for h in range(len(cross)//3):
        # A receipt at r contains a word authored at r-1. Meet at most
        # two steps from the opening. Keep polynomials for just one home.
        start = [list(_expand(3*h+i, inverse, 2)) for i in range(3)]
        for j in range(3):
            end = list(_expand(cross[3*h+j], forward, 3))
            for r in range(1, 7):
                cut = min(2, r-1)
                b, scale = end[r-1-cut]
                for i in range(3):
                    a, denominator = start[i][cut]
                    total = sum(v*b.get(mask, 0) for mask, v in a.items())
                    result[h, i, j, r] = Fraction(total, denominator*scale)
    return result


def control(level, turn=None):
    """Constant turn (+1 or -1) or independent fair turns (None) per home and entry."""
    if turn not in (None, -1, 1):
        raise ValueError("Expected a unit turn or None")
    choices = (-1, 1) if turn is None else (turn,)
    cross, result = _cross(level), {}
    # Each realization permutes the bits independently of their values.
    # The correlation equals the probability of this particular return.
    for source in range(len(cross)):
        h, i = divmod(source, 3)
        paths, total = {source: 1}, 1
        for r in range(1, 7):
            for j in range(3):
                result[h, i, j, r] = Fraction(paths.get(cross[3*h+j], 0), total)
            if r == 6:
                break
            onward = defaultdict(int)
            for edge, weight in paths.items():
                peer, slot = divmod(cross[edge], 3)
                for d in choices:
                    onward[3*peer + (slot+d) % 3] += weight
            paths, total = onward, total*len(choices)
    return result
