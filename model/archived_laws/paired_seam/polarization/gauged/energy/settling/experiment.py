"""Two clocks and three occupied modes at a time in the settled word."""

from dataclasses import dataclass

import numpy as np

from .....reader import Band
from ...law import prices
from .contact import Report, quadratic
from .phase import SHORT_RADIUS, allowance, fit, predicted, send
from .words import MAX_WORD, exchange_cost


# One polarized orbital of each component, on the same spin axis.
AXES = (0, 2, 4, 6, 8)


@dataclass(frozen=True)
class Setting:
    reader: int
    mode: int
    change: str
    other: int = -1
    other_mode: int = -1


def settings(x, y):
    for i in AXES:
        for change in ("base", "reverse", "loop"):
            yield Setting(x, i, change)
        for j in (*AXES, i+1):
            yield Setting(x, i, "source", y, j)


def face(net, x):
    return next(row for row in net.loops if x in row)


def addresses(net):
    a = int(net.neighbours[0, 0])
    c = int(net.neighbours[a, (tuple(net.neighbours[a]).index(0)+1) % 3])
    if c == 0 or c in net.neighbours[0]:
        raise ValueError("Need a remote third observer")
    return 0, a, c


def extent(net, x):
    row = face(net, x)
    return 1+sum(y in row for y in net.neighbours[x])/3


def contrast(net, final, repair, setting):
    """Difference of the two diagonal means. Flip only the selected orbital."""
    x, i = setting.reader, setting.mode
    adjacent = tuple(map(int, net.neighbours[x]))
    current = final[x]
    neighbours = [final[y] for y in adjacent]
    loop_factor = 0.
    if setting.change == "reverse":
        current = Report(current.counter, current.word ^ MAX_WORD ^ (1 << i))
        neighbours = [Report(y.counter, y.word ^ MAX_WORD) for y in neighbours]
    elif setting.change == "source":
        # A non-neighbour has no incident term with this home.
        if setting.other == x or setting.other not in range(len(final)):
            raise ValueError("Need a second home")
        if setting.other in adjacent:
            j = adjacent.index(setting.other)
            y = neighbours[j]
            neighbours[j] = Report(y.counter, y.word ^ (1 << setting.other_mode))
    elif setting.change == "loop":
        loop_factor = extent(net, x)*prices()[1]
    elif setting.change != "base":
        raise ValueError("Unknown preparation")
    other = np.array([y.word for y in neighbours])
    coupling = repair.coupling

    def local(value):
        a, b = quadratic(value.hand, neighbours, coupling)
        exchange = exchange_cost(value.word, other, net.weight[x]).sum()
        return ((a*value.counter-b)*value.counter + 2*coupling*exchange/3
                + coupling*value.hand*value.counter*loop_factor)

    return float(local(Report(current.counter, current.word ^ (1 << i)))-local(current))


def short_gate(n):
    """Safe global bound on the four deposited uniform sectors, in transport units."""
    return .008/(2*800*n)


def appointments(net, final, repair, homes, *, unfiltered=False):
    """Exact diagonal means or envelopes for every compatible unfiltered reading."""
    if len(set(final)) != 1 or final[0].word not in (0, MAX_WORD):
        raise ValueError("A common polarized report is required")
    x, a, c = homes
    ticks = (.011, .0125, .0095)
    if unfiltered:
        ticks = tuple(short_gate(len(final))*h/.0125 for h in ticks)
    clock = dict(zip(homes, ticks, strict=True))
    data = {}
    raw = {}
    for pair in ((x, a), (a, x), (a, c), (c, a)):
        for s in settings(*pair):
            if s not in data:
                value = contrast(net, final, repair, s)*clock[s.reader]
                if unfiltered:
                    # Twice the count and Taylor error covers every reported interval.
                    # Include roundoff for the small quadratures and generator entries.
                    guard = 2*allowance(.008, SHORT_RADIUS)+1e-11*abs(value)+1e-23
                    data[s] = Band(value-guard, value+guard)
                else:
                    raw[s] = send(value)
                    data[s] = predicted(value)
                    fit(raw[s])
    return clock, data, raw
