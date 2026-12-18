"""Compare moving one occupation along the two arcs of the same hexagon."""

import numpy as np

from ...law import charges, prices
from ...timing.reader import overlap
from .bank import receivers
from .coherent import PRECISION
from .neutral import emit, work
from .occupation import E, MOVES
from .phase import counts, predicted
from .route_reader import External, Local, predict, subtract
from .source import controls
from .words import STRENGTH


TICKS = ((.011, .0095, .0125), (.0125, .011, .0095))


def geometry(net):
    a, homes = receivers(net)
    ring = next(f for f in net.loops if a in f and 0 not in f)
    face = ring[ring.index(a):]+ring[:ring.index(a)]
    b = face[2]
    outside, = (int(y) for y in net.neighbours[b] if y not in face)
    if (len(face) != 6 or b in net.neighbours[a]
            or set(net.neighbours[outside]) & set(face) != {b}
            or set(net.neighbours[0]) & set(face) != {a}):
        raise ValueError("Both witnesses must be outside the face")
    other = (outside, *(int(y) for y in net.neighbours[b] if y != outside))
    return (face[:3], (a, *face[:1:-1])), ((a, homes), (b, other))


def endpoint(net, final, repair, star, ticks, j, sign, price):
    """The witness sees just one end of the field and the changed matter there."""
    lost, new = (E[j], 0*E[j]) if sign == -1 else (0*E[j], E[j])
    phases, base, extra, _ = emit(net, final, repair, lost, new, ticks, star=star)
    m = np.array(STRENGTH)*abs(final[0].counter)
    # The neighbouring home has half the first link price, with kernel weight 1/3.
    effect = ticks[0]*repair.coupling*price*m/6
    measured = Local(phases[:10]-2*effect, base, extra-abs(MOVES) @ effect)
    for row in (measured.parity, measured.reference, measured.moved):
        predicted(float(abs(row).max()), power=PRECISION)
    return measured


def cost(net, final, repair, path, i, j, price):
    """Evaluate the two matter words and the actual electric profile of the path."""
    a, b = path[0], path[-1]
    m = np.array(STRENGTH)*abs(final[0].counter)
    h = repair.coupling
    start = work(net, a, m, h, E[i], 0*E[i])
    end = work(net, b, m, h, 0*E[j], E[j])
    field = np.zeros(len(final))
    for u, v in zip(path[:-1], path[1:], strict=True):
        if v not in net.neighbours[u]:
            raise ValueError("Missing connection")
        field[u] += price/2
        field[v] += price/2
    trace = np.full(len(final), -m.sum())
    trace[a] += m[i]
    trace[b] += m[j]
    interaction = trace @ (field+field[net.neighbours].mean(axis=1))
    return float(TICKS[0][0]*(start+end+field.sum()-h*interaction))


def compare(net, final, repair):
    if not repair.coupling:
        return {"resolved": False}
    paths, stars = geometry(net)
    left, right = [External(controls(net, final, repair, times, star=star), envelope=True)
                   for star, times in zip(stars, TICKS, strict=True)]
    examples = []
    for component, charge in enumerate(charges(repair.branch)):
        price = prices()[charge]
        i, j = 2*component, 2*component+1
        first = endpoint(net, final, repair, stars[0], TICKS[0], i, -1, price)
        second = endpoint(net, final, repair, stars[1], TICKS[1], j, 1, price)
        report = predict(left, right, first, second)
        short, long = [cost(net, final, repair, path, i, j, price) for path in paths]
        for key, actual in (("short", short), ("long", long)):
            if not report[key].low <= actual <= report[key].high:
                raise ArithmeticError("Missed the withheld path reading")
        residual = subtract(report, predicted(short, power=PRECISION),
                            predicted(long, power=PRECISION))
        overlap(residual, report["material"])
        examples.append({"external": report, "short": short, "long": long,
                         "subtracted": residual})
    # Two local calibrations and nineteen comparisons at each end, plus both paths.
    means = (2*(380+10+18)+2)*2*(PRECISION+1)
    return {"resolved": True, "paths": paths, "stars": stars,
            "tick_settings": TICKS, "one_transfer_means": means, "shots_per_mean": counts(means),
            "examples": examples}
