"""Check rotations, exchange and transport of the rotated input after payment."""

from math import log, sqrt

import networkx as nx
import numpy as np

from ..interchange import fork
from ..joint_price import bath
from ..lift import paths, pilot, turn


CREDIT = .034
RESERVE = 512
REPEATS = 5
SHOTS = 2**15
DRAWS = 2*5
RADIUS = sqrt(log(2*DRAWS/.01)/(2*SHOTS))
# The two independently filtered pulse banks agree to about 1.2e-9.
# This numerical consistency check is included separately in the budget.
PULSE = 1e-7


def allowance(distance, length, peak):
    """From the whole accepted band to terminal events with finite work."""
    h, g = CREDIT, bath.G
    width, initial = 3e-12, 1.04
    if not (0 <= distance and 0 <= peak and length > 0):
        raise ValueError("Check command lengths")
    # H' = N + T. Bound N and N^2 on all vectors in H' <= h.
    first = h+sqrt((6*g+width)*h)
    second = (h+6*g+width)*first + 3*g*(2*sqrt((h+1.25)/8)+1/8)
    retained, power = 96, 32
    # Hold a copy of the input address until the return is complete.
    total = (sqrt(distance)+sqrt(peak))**2
    moment = (sqrt(retained+power*1.25+initial)+sqrt(total/8))**2
    steps = 2*distance+length+8
    if not moment < RESERVE:
        raise ValueError("Check the energy reserve")
    error = 2*(2*second/retained**2+steps*(moment/RESERVE)**power)
    return dict(distance=distance, commands=steps, displacement=total, moment=moment,
                error=error)


def predict(book, fixture):
    """The two independent pulse banks predict the contrast with a mixed donor."""
    forecasts = []
    for vectors in pilot.tables(book, fixture):
        rows = []
        for routes in book.routes:
            a, b = routes[0]
            inner, _ = paths.track(a, b)
            angle = turn.predict(turn.rotate(vectors, inner), turn.rotate(vectors, a))
            t = turn.repeat(angle, REPEATS)
            reversal = turn.choose(vectors, (a, b), True)
            rows.append([(1-t)/2, .75, (1-t*t)/2, .25,
                         (1-turn.repeat(angle, reversal))/2])
        forecasts.append(rows)
    np.testing.assert_allclose(*forecasts, atol=PULSE, rtol=0)
    return np.array(forecasts[0])


def probability(relative):
    """Trace out the maximally mixed second input. Test all primary inputs."""
    port = (np.eye(4)-relative)/2
    effect = (port.conj().T @ port).reshape(2, 2, 2, 2)
    primary = np.trace(effect, axis1=1, axis2=3)/2
    p = float(primary[0, 0].real)
    np.testing.assert_allclose(primary, p*fork.I, atol=1e-11, rtol=0)
    return p


def check(book, side, live):
    data = fork.junction(book, side)
    a, b = book.routes[side][0]
    inner, _ = paths.track(a, b)
    sequence, peak = paths.track(inner, a)
    if set(live[data.h]) != {data.a, data.b, data.c} or data.mate not in live[data.b]:
        raise ValueError("Invalid probe on the mobile chart")
    # The full port order and each local Pauli frame may differ from
    # the small junction. Enrol every port here before doing the replay.
    for site in data.ports:
        data.ports[site] = sorted(live[site])
    unit = fork.passage(data, sequence, True)
    spin = np.linalg.matrix_power(unit, REPEATS)
    reversal = turn.choose(book.vectors, (a, b), True)
    turn_both = np.kron(spin, fork.I)
    swap, extra = fork.compare(data, data.h)
    parallel, _ = fork.compare(data, data.h, enabled=False)
    echo = swap.conj().T @ turn_both.conj().T @ swap @ turn_both
    results = [probability(op) for op in (turn_both, swap, echo, parallel)]
    results.append(probability(np.kron(np.linalg.matrix_power(unit, reversal), fork.I)))
    # A separate label that stays put commutes with the exchange.
    hidden = np.kron(np.eye(4), spin)
    independent = np.kron(swap, fork.I)
    other = independent.conj().T @ hidden.conj().T @ independent @ hidden
    np.testing.assert_allclose(other, np.eye(8), atol=1e-11, rtol=0)

    distances = nx.single_source_shortest_path_length(live, data.h)
    if len(distances) != len(live):
        raise ValueError("Missing origin in the delivery test")
    length = max(2*REPEATS, reversal)*len(sequence)
    # Allow two rotation words and two relative exchanges. Each relative
    # exchange can use both the crossed and retraced branch sequentially.
    budget = allowance(max(distances.values()), length+4*10, max(peak, extra))
    budget["reversal"] = reversal
    systematic = budget["error"]+length*2e-6
    return results, budget, systematic


def experiment(live):
    book, fixture = paths.prepare()
    forecast = predict(book, fixture)
    rng = np.random.default_rng(2881197)
    readings = []
    for side, expected in enumerate(forecast):
        p, budget, systematic = check(book, side, live)
        np.testing.assert_allclose(p, expected, rtol=0, atol=PULSE)
        counts = rng.binomial(SHOTS, p)
        readings.append(dict(hub=book.tips[side][0], prediction=expected.tolist(),
                             replay=p, reserve=budget, counts=counts.tolist(),
                             radius=RADIUS+systematic+PULSE))
    return readings
