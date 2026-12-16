"""One free interval between two recorded charge positions and field checks."""

from collections import Counter
from math import exp, sqrt

from ..joint_price import bath
from . import probe


def fourth(graph, x):
    """Bound the fourth centered vacuum moment at x, in units of g^4."""
    counts = Counter()
    for y in graph[x]:
        counts[y] += abs(graph.degree(x)-graph.degree(y))
        counts.update(iter(graph[y]))
    return sum(k*k for k in counts.values())


def first_neighbour(graph, size):
    """Uniform bound for every starting position, spin and memory reference."""
    g = bath.G
    if not (0 <= size <= .053 and max(dict(graph.degree).values()) <= 3):
        raise ValueError("Check displacement or port count")
    vacuum = exp(-size/2)
    ratio = max(fourth(graph, x)/graph.degree(x) for x in graph)
    t = ratio*g*g/vacuum**2
    # Lower polynomial for x sin x. Jensen is applied to the x^2-weighted law.
    c = 1/120-(6*g)**2/5040
    if not (c > 0 and 2*c*t < 1/6):
        raise ValueError("Moment comparison needs a different polynomial")
    compressed = g*vacuum*(1-t/6+c*t*t)
    leak = (3*g)**2*(1-vacuum**2)/2
    # Change from exact to affordable waves, sandwiched by vacuum projections.
    cap = ((1.04+6*g+3e-12)/probe.RESERVE)**2
    signal = max(0., compressed-leak-cap-3e-12)
    return dict(ratio=ratio, compressed=compressed, leak=leak, reserve_loss=cap,
                first_flag=1-probe.CREDIT/.05, neighbour=signal**2)
