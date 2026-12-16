"""Independent path sum on the two-contact routes. Keep all electric writes."""

from collections import defaultdict
from itertools import product

import numpy as np

from ...interchange.fork import AXES, I
from ..survey import dynamics
from . import circuits, pulse


def word(net, tips, hops, memory):
    """Amplitude on the port memories and the integer increment of each electric link."""
    operators = {tip: I for tip in tips}
    current = defaultdict(int)
    for i, j in hops:
        a, b = tips[i], tips[j]
        mid = circuits.relay(net, a, b)
        for u, v in ((a, mid), (mid, b)):
            edge = min(u, v), max(u, v)
            orientation = 1 if u < v else -1
            old = current[edge]*orientation
            current[edge] = dynamics.swap_term(5, 0, old).flux*orientation
            if memory:
                for x, y in ((u, v), (v, u)):
                    axis = sorted(net[x]).index(y)
                    operators[x] = AXES[axis] @ operators.get(x, I)
                operators[u] = -1j*orientation*operators[u]
    return operators, current


def mean(*words):
    """Normalized trace of the product on every participating two-level memory."""
    scalar = 1.
    for site in set().union(*words):
        value = I
        for row in words:
            value = value @ row.get(site, I)
        scalar *= np.trace(value)/2
    return scalar


def histories(protocol):
    """Do the occupied-to-vacant transfers. Retain the output from each coherent history."""
    initial = pulse.outcomes(protocol)[0]
    rows = [(initial, (), 1.)]
    for layer, time in protocol:
        for i, j in layer:
            fresh = []
            for state, path, amp in rows:
                if (i in state) == (j in state):
                    fresh.append((state, path, amp))
                    continue
                other = tuple(sorted(set(state) ^ {i, j}))
                step = (i, j) if i in state else (j, i)
                if time == 1:
                    fresh.append((state, path, amp*(1-1j)/2))
                    fresh.append((other, path+(step,), amp*(1+1j)/2))
                elif time == 2:
                    fresh.append((other, path+(step,), amp))
                else:
                    raise ValueError("Unsupported pulse length")
            rows = fresh
    return rows


def replay(net, tips, protocol, radius=0, memory=True, prepared=True, marked=False):
    """A fixed lower arm, the opposite mark neutral. No exchange sign in these gates."""
    if radius < 0 or int(radius) != radius or (len(tips) == 3 and radius):
        raise ValueError("Invalid coherent field support")
    loop = ((0, 3), (3, 2), (2, 1), (1, 0)) if len(tips) == 4 else ()
    check, field = word(net, tips, loop, memory)
    if memory and loop:
        np.testing.assert_allclose([mean(check), mean(check, check)], [0., 1.], atol=1e-14)
    alternatives = defaultdict(list)
    for state, path, amplitude in histories(protocol):
        operator, writes = word(net, tips, path, memory)
        edges = sorted(set(field) | set(writes))
        for k in range(-radius, radius+1):
            values = tuple((e, writes[e]+k*field[e]) for e in edges if writes[e]+k*field[e])
            key = state, values, path if marked else ()
            alternatives[key].append((amplitude/np.sqrt(2*radius+1), operator))
    result = np.zeros(len(pulse.outcomes(protocol)), complex)
    for (state, _, _), group in alternatives.items():
        for (x, p), (y, q) in product(group, repeat=2):
            adjoint = {i: z.conj().T for i, z in p.items()}
            factor = mean(adjoint, q)
            if memory and loop and prepared:
                factor += mean(check, adjoint, q)
            result[pulse.outcomes(protocol).index(state)] += x.conjugate()*y*factor
    if max(abs(result.imag)) > 1e-13 or min(result.real) < -1e-13 or abs(result.sum()-1) > 1e-13:
        raise ValueError("Unresolved history sum")
    return result.real


def compare(data, first, triangle):
    net, slots = circuits.patch(data)
    scores = []
    for side in range(2):
        tri = slots[triangle, side]
        tips = slots[first, side]
        for memory in (True, False):
            z = []
            for protocol, marks, radius in ((pulse.THREE, tri, 0), (pulse.FOUR, tips, 0),
                                             (pulse.ONE, tips, 4), (pulse.FOUR, tips, 4)):
                rates = replay(net, marks, protocol, radius, memory)
                z.append(float(pulse.contrast(protocol, rates)))
            scores.append(z)
    return scores
