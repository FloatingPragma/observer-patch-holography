"""Enumerate registration, decision strings and calibrated late responses."""

from functools import cache
from itertools import product
import json

from ..janus import network
from ..janus_balance import menu
from ..janus_balance.exact import Q
from ..janus_exchange.audit import check
from . import audit, law


def triangles():
    # The 20 elementary faces are all cyclically adjacent pairs on a ring.
    kinds = {}
    for i in network.ports:
        near = network.frames.R[i]
        for j, k in zip(near, near[1:] + near[:1], strict=True):
            vector = audit.expected((i, j, k, i)) if i == 0 and j == 1 else None
            # Go around the face and project along the original transverse axis.
            y = law.axis(j)
            for a, b in ((i, j), (j, k), (k, i)):
                y = law.carry(a, b, y)
            if vector is not None:
                check(y == tuple(vector[s] for s in menu.AXES))
            score = (5 * law.inner(y, law.axis(j)) - 1) / 4
            kinds[score] = kinds.get(score, 0) + 1
    return [[x.coefficients(), n] for x, n in sorted(kinds.items())]


@cache
def fixed(frame):
    return menu.dot(1, frame[7])


def scores(cycle, k):
    path = cycle * k + (0,)
    registered = audit.expected(path)[7]
    # Group the fixed memory control by its accumulated native relabelling.
    controls = {law.IDENTITY: Q(1)}
    for p, q in zip(path[:-1], path[1:], strict=True):
        prob = (1 + menu.dot(p, q)) / 2
        step = {}
        for frame, value in controls.items():
            for new, weight in ((frame, prob), (law.next_frame(frame, p, q), 1 - prob)):
                step[new] = step.get(new, Q()) + value * weight
        controls = step
    check(sum(controls.values()) == 1)
    control = sum(mass * fixed(frame) for frame, mass in controls.items())
    return {
        arm: v.coefficients()
        for arm, v in zip(law.ARMS, (registered, control, menu.dot(1, 7)), strict=True)
    }


def closure():
    # The set of possible endpoints of the transported tangent at port 0.
    # All triangles based at 0, including oblique edges and repeated ports.
    phases = {}
    for a, b in product(network.ports, repeat=2):
        path = (0, a, b, 0)
        if any(u == network.opp[v] for u, v in zip(path[:-1], path[1:], strict=True)):
            continue
        r = audit.expected(path)
        c = (5 * r[1] - 1) / 4
        phases[c] = phases.get(c, 0) + 1
    return [[x.coefficients(), n] for x, n in sorted(phases.items())]


def certificate():
    return dict(
        faces=triangles(),
        loops=closure(),
        forecasts=[
            {
                key: scores(cycle, k)
                for key, cycle in (("forward", (0, 1, 7)), ("reverse", (0, 7, 1)))
            }
            for k in (1, 3)
        ],
    )


if __name__ == "__main__":
    print(json.dumps(certificate(), indent=2))
