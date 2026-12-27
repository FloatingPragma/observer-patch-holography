"""Count test for a specified family of fresh measurements, with arbitrary idle waits."""

from itertools import product
from math import hypot

from . import paired, returns


def value(word):
    # Positive means the tested orientation, independent of observer's hand.
    choices = {"same": .5+1j*paired.C, "opposite": .5-1j*paired.C, "fair": .5, "plain": 1.}
    z = complex(paired.S)
    for action in word:
        z *= choices[action]/3
    return .8*z.imag - z.real


def support():
    wanted = ("same", "same")
    menu = ("same", "opposite", "fair", "plain")
    rivals = [(value(word), word) for n in range(4) for word in product(menu, repeat=n)
              if word != wanted]
    tail = paired.S*hypot(1, .8)/3**4
    next_best, competitor = max(rivals)
    if not tail < next_best < value(wanted):
        raise ValueError("Check count witness")
    return value(wanted), next_best, competitor


def bound(data):
    h = data["hand"]
    if h not in (-1, 1):
        raise ValueError("Specify a turning service")
    target, limit, _ = support()
    _, d, (_, x, y) = returns.measure(data["rows"][1])
    score = .8*h*y-x
    lower = score-1.8*d
    return score, lower, max(0, (lower-limit)/(target-limit))


if __name__ == "__main__":
    print(support())
    for record in returns.records():
        if record["hand"]:
            print(record["level"], record["hand"], *bound(record))
