"""Enumerate the complete private ticket independently of the public detector."""

from itertools import product

from ..janus import network
from ..janus_exchange.audit import check
from . import law, menu
from .exact import Q, ROOT


def events(setting, p):
    """Sum both unused and used alternatives, keeping the public sign."""
    rows = {}
    for k, m in enumerate(setting.masses):
        if m == 0:
            continue
        for sign, i, j in product(
            (-1, 1), range(len(setting.outlets)), range(len(setting.outlets))
        ):
            prob = m * setting.plus[k][i] * setting.minus[k][j] / 2
            if prob == 0:
                continue
            x, tag = law.route(p, setting, (k, sign, i, j))
            event = tag, x
            rows[event] = rows.get(event, Q()) + prob
    check(sum(rows.values()) == 1)
    return rows


def probabilities(setting, p):
    rows = events(setting, p)
    totals = []
    for row in setting.outlets:
        a, b = [rows.get((row.tag, x), Q()) for x in (-1, 1)]
        check(a == b)
        totals.append(a + b)
    return totals


def single_pole_leak(setting, p, k):
    """Unnormalized masses for 'axis k AND outlet i' in a modified detector."""
    branch = setting.plus if network.side(p, menu.AXES[k]) == 1 else setting.minus
    return tuple(setting.masses[k] * w for w in branch[k])


def equivalence(masses):
    ring = network.frames.R[0]
    g = ROOT / 5
    a, b = masses(0), masses(network.opp[0])
    rows = [masses(i) for i in ring]
    mean = [sum(x) / 5 for x in zip(*rows, strict=True)]
    poles = [((1 + g) * p + (1 - g) * q) / 2 for p, q in zip(a, b, strict=True)]
    return mean, poles


def extreme():
    """A signed setting allowed by the fixed frame but too large under turns."""
    # The moment is the sum of two nonadjacent directions.
    row = menu.sharp_outlet(0)
    other = menu.sharp_outlet(2)
    d = tuple(x + y for x, y in zip(row.flow, other.flow, strict=True))
    scale = 2 * sum(map(abs, d))
    a = menu.Outlet((0, 1), Q(1) / 2, tuple(x / scale for x in d))
    return a, menu.remainder([a], (0, -1))


def certificate():
    m = menu.joint()
    values = []
    for p in network.ports:
        a, b, c = probabilities(m, p)
        check(a == 5 * (1 + menu.dot(p, 0)) / 16 and b == 5 * (1 + menu.dot(p, 2)) / 16)
        check(a + b + c == 1 and min(a, b, c) >= 0)
        values.append([w.coefficients() for w in (a, b, c)])
    ordinary = equivalence(lambda p: probabilities(m, p))
    check(ordinary[0] == ordinary[1])
    leaked = equivalence(lambda p: single_pole_leak(m, p, 0))
    check(leaked[0] != leaked[1])
    ev = extreme()
    check(not menu.robust(ev[0]))
    extra = menu.compile_menu(ev, all_turns=False)
    return dict(
        axes=list(menu.AXES),
        masses=[r.coefficients() for r in m.masses],
        flows=[[d.coefficients() for d in row.flow] for row in m.outlets],
        outcomes=values,
        match=[x.coefficients() for x in ordinary[0]],
        leaked=[[x.coefficients() for x in row] for row in leaked],
        native_only=[probabilities(extra, p)[0].coefficients() for p in network.ports],
    )
