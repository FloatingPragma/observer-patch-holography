"""Compile a conditional sharp reply into ordinary private signs and fair bits."""

from fractions import Fraction
from functools import cache
from math import comb

from ..janus import law
from .exact import Q
from .steering_prediction import G, conditional


@cache
def counts(n):
    p, q = (1+G)/2, (1-G)/2
    masses = []
    for k in range(n+1):
        mass = Q(comb(n, k))
        for _ in range(k):
            mass *= p
        for _ in range(n-k):
            mass *= q
        masses.append(mass)
    return tuple(masses)


def envelope(n, mean):
    """Greatest sqrt(5) coefficient at fixed rational coefficient."""
    weights = counts(n)
    left = mean
    rule = [Fraction(0)]*(n+1)
    for k in range(n, -1, -1):
        take = min(left, weights[k].a)
        rule[k] = take/weights[k].a
        left -= take
    return sum(w.b*r for w, r in zip(weights, rule, strict=True)), tuple(rule)


@cache
def compile_reply(probability, limit=13):
    """Shortest worst-case budget, with unused private draws allowed."""
    for n in range(limit+1):
        bound, greedy = envelope(n, probability.a)
        if abs(probability.b) <= bound:
            ratio = abs(probability.b)/bound if bound else Fraction(0)
            rule = tuple((1-ratio)*probability.a+ratio*v for v in greedy)
            if probability.b < 0:
                rule = rule[::-1]
            if min(rule) >= 0 and max(rule) <= 1:
                return rule
    raise ValueError("Outside the allowed sign budget")


def draw(rule, rng):
    """Only compare(0,1) products leave the private native draw."""
    positives = 0
    for _ in range(len(rule)-1):
        pole, _ = law.exact_pole(1, iter(lambda: rng.getrandbits(64), None))
        positives += law.compare(*law.reports(0, 1, pole)) == 1
    chance = rule[positives]
    return 1 if rng.randrange(chance.denominator) < chance.numerator else -1


def reply(question, reported_axis, reported_sign, rng):
    """Use only after an actual report. Its direction and sign remain visible."""
    probability = (1+conditional(question, reported_axis, reported_sign))/2
    return draw(compile_reply(probability), rng)
