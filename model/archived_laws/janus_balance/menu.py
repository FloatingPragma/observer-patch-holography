"""Six local comparisons route any finite balanced question on the native menu."""

from dataclasses import dataclass
from functools import cache

from ..janus import network
from .exact import Q, ROOT, choose, pair, word64

AXES = tuple(p for p in network.ports if p < network.opp[p])
H = 1 + ROOT


def dot(p, q):
    sign = network.side(p, q)
    return Q(sign) if q in (p, network.opp[p]) else sign * ROOT / 5


@dataclass(frozen=True)
class Outlet:
    tag: tuple[int, int]
    load: Q
    flow: tuple[Q, ...]


def sharp_outlet(p, amount=Q(1), tag=None):
    """The calibrated switch currents of one sharp Janus outlet."""
    amount = pair(amount)
    return Outlet(
        (p, 1) if tag is None else tag,
        amount / 2,
        tuple(amount * dot(p, q) / (2 * H) for q in AXES),
    )


def remainder(rows, tag):
    rows = tuple(rows)
    return Outlet(
        tag,
        1 - sum(row.load for row in rows),
        tuple(-sum(row.flow[i] for row in rows) for i in range(6)),
    )


def allocation(row):
    """Use only the six measured switch currents and a neutral reserve."""
    a, d = row.load, row.flow
    if len(d) != 6 or a < 0:
        raise ValueError("Invalid current")
    for p, x in zip(AXES, d, strict=True):
        if sum(dot(p, q) * y for q, y in zip(AXES, d, strict=True)) != 2 * x:
            raise ValueError("Current outside the three-dimensional span")
    slack = a - sum(map(abs, d))
    if slack < 0:
        raise ValueError("Inadequate load")
    return tuple(abs(x) + slack / 6 for x in d)


def robust(row):
    return H * H * sum(x * x for x in row.flow) <= 2 * row.load * row.load


@dataclass(frozen=True)
class Menu:
    outlets: tuple[Outlet, ...]
    masses: tuple[Q, ...]
    plus: tuple
    minus: tuple

    def draw(self, words):
        """Both private alternatives are assigned before the input is read."""
        k = choose(self.masses, words)
        orientation = 1 if word64(next(words)) & 1 else -1
        return k, orientation, choose(self.plus[k], words), choose(self.minus[k], words)


def compile_menu(outlets, *, all_turns=True):
    """A signed tag is a detector setting and the post-answer direction."""
    outlets = tuple(outlets)
    if len({r.tag for r in outlets}) != len(outlets):
        raise ValueError("Reply tags collide")
    if any(
        p not in network.ports or w not in (-1, 1) for p, w in (r.tag for r in outlets)
    ):
        raise ValueError("Invalid reply address")
    if sum(r.load for r in outlets) != 1:
        raise ValueError("Total load must be one")
    weights = [allocation(r) for r in outlets]
    if all_turns and not all(map(robust, outlets)):
        raise ValueError("A turned current can exceed its load")
    masses = tuple(sum(w[k] for w in weights) for k in range(6))

    def slots(k, side):
        if sum(row.flow[k] for row in outlets) != 0:
            raise ValueError("Unbalanced comparison")
        if masses[k] == 0:
            return ()
        return tuple(
            (w[k] + side * row.flow[k]) / masses[k]
            for w, row in zip(weights, outlets, strict=True)
        )

    return Menu(
        tuple(outlets),
        masses,
        tuple(slots(k, 1) for k in range(6)),
        tuple(slots(k, -1) for k in range(6)),
    )


@cache
def sharp(p):
    return compile_menu((sharp_outlet(p), sharp_outlet(network.opp[p], tag=(p, -1))))


@cache
def joint(p=0, q=2):
    rows = (sharp_outlet(p, Q(5) / 8), sharp_outlet(q, Q(5) / 8))
    return compile_menu((*rows, remainder(rows, (p, -1))))
