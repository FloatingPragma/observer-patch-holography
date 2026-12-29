"""Two angular scores from delivered Janus words. No sign products enter the scores."""

from collections import Counter
from math import log, sqrt

from ..janus import network
from .law import signed


def angle(p, q):
    if p == q:
        return "same"
    if p == network.opp[q]:
        return "opposite"
    return "acute" if network.side(p, q) == 1 else "obtuse"


def observe(previous, current):
    return angle(signed(previous[-1]), signed(current[-1]))


def select(previous, received):
    def negative(word):
        return sum(p.x < 0 for p in word) % 2

    bits = [negative(previous)] + [negative(word) for _, word in received]
    return "short" if sum(bits) % 2 else "long"


def count(book):
    tally = {"long": Counter(), "short": Counter()}
    for previous, entry in zip(book, book[1:]):
        if entry.reply:
            key = select(previous.reply, entry.received)
            tally[key][observe(previous.reply, entry.reply)] += 1
    return tally


def scores(tally):
    n = sum(tally.values())
    a, b, c, d = (tally.get(k, 0) for k in ("same", "opposite", "acute", "obtuse"))
    return (a-b+(c-d)/sqrt(5))/n, (6*(a+b)/n-1)/5


def compare(tally, short, control):
    target = (1/16, 1/64)
    if short:
        target = 1/4, -1/8 if control else 1/8
    for name, estimate, y, width in zip(
        ("vector", "axis"), scores(tally), target, (2, 6/5), strict=True
    ):
        error = width * sqrt(log(64/0.05)/(2*sum(tally.values())))
        yield name, estimate, y, error, abs(estimate-y) <= error
