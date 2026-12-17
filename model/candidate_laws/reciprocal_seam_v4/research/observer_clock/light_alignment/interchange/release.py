"""Release two aligned charges on three simultaneous contacts with the field live."""

from dataclasses import dataclass, replace
import json

import numpy as np
from scipy.sparse import eye, kron

from ..carrier_test import flight
from ..joint_price import bath, ground, supplier
from ..lift import paths
from ..pair_source import loops
from ..remote import payment
from . import fork


# Occupancy of A, B, C. H carries the balance of two. Start in HB.
STATES = np.array([[0, 1, 0], [1, 1, 0], [1, 0, 0],
                   [1, 0, 1], [0, 0, 1], [0, 1, 1]])
FLIPS = np.array([[1, 0, 3, 2, 5, 4], [5, 2, 1, 4, 3, 0]])


@dataclass(frozen=True)
class Space:
    booking: bath.Booking
    frame: np.ndarray
    cap: int
    g: float = bath.G


def setups(book):
    chart, d, curl = loops.geometry()
    columns = []
    for side in range(2):
        data = fork.junction(book, side)
        j = bath.J*(1-2*side)
        fields = bath.source.positions(None, -bath.J, 0, 0)
        first = loops.route(chart, fields)
        first += loops.route(chart, {(data.mate, data.b): j})
        columns.append(first)
        for leaf in [data.a, data.b, data.c]:
            columns.append(loops.route(chart, {(data.h, leaf): j}))
    columns.append(loops.route(chart, bath.source.positions(None, -bath.J, 0, 0)))
    probes = np.column_stack(columns).astype(float)
    ref = bath.project(chart, d, probes)
    weights = np.vstack((np.ones(6), (STATES-STATES[0]).T))
    for k in (0, 4):
        stock = slice(k, k+4)
        wires = np.rint(probes[:, stock] @ weights).astype(np.int64)
        checks = payment.bracket(d, curl, wires)
        values = bath.CHI*np.sum((ref.gradient[:, stock] @ weights)**2, axis=0)
        for price, row in zip(values, checks, strict=True):
            low, high = map(float, row)
            if not low*bath.CHI/loops.SCALE**2-1e-12 < price < high*bath.CHI/loops.SCALE**2+1e-12:
                raise ValueError("The charged placements disagree")
        shift = ref.alpha[:, k+1:k+4] @ weights[1:]
        overlap = np.exp(-np.linalg.norm(ref.alpha[:, k])**2)
        receipt = supplier.scan(values[0], values[0], values[0]+1/20, overlap)
        # Also allow the first source to run the rotation before opening B.
        extra = values[0]-bath.CHI*np.linalg.norm(ref.gradient[:, -1])**2
        weight = np.exp(-np.linalg.norm(ref.alpha[:, k]-ref.alpha[:, -1])**2)
        receipt["second_load"] = supplier.scan(extra, extra, extra+1/20, weight)
        yield bath.Booking(ref.theta, STATES, values, shift, FLIPS), receipt


def contact(booking, frame, cap, negative):
    """Keep the spin comparison at the closing link of the six placements."""
    domain = Space(booking, frame, cap)
    projected = flight.Contact(domain)
    size = projected.matrix.shape[0]//6
    if negative:
        cut = np.zeros((6, 6))
        cut[0, 5] = cut[5, 0] = 2*domain.g
        projected.matrix += kron(cut, eye(size), format="csr")
    return projected


def evolve(booking, steps, cap, negative):
    """Propagate the field and the positions before the terminal report."""
    # The sum of the three outward writes is a pure gradient. Choose just
    # two seeds for the mode basis, retaining all three in the actual operator.
    frame = ground.subspace(replace(booking, positions=STATES[:, :2]), steps)
    projected = contact(booking, frame, cap, negative)
    size = projected.matrix.shape[0]//6
    initial = np.zeros((6, size), dtype=complex)
    initial[0, 0] = 1.
    start = flight.Wave(initial, 0.)
    # Remove a global phase to reduce the time polynomial error.
    centre = booking.static[0]+2*bath.G
    projected.matrix -= centre*eye(6*size, format="csr")
    one = projected.count(start)
    two = projected.count(one)
    hits = np.linalg.norm(two.state[3])
    # On a two-particle word exactly two spokes join an occupied end to a vacancy.
    adjacent = np.roll(two.state, 1, axis=0)
    if negative:
        adjacent[0] *= -1
    net = 2*bath.G*np.vdot(two.state, adjacent).real
    net_error = 2*bath.G*two.tolerance()
    # A finite reserve for the switch into and out of the live fork.
    if max(booking.static) >= .25 or max(bath.cost(booking)[0][[1, 5]]) >= .4:
        raise ValueError("Check the energy moments of this release")
    switch_error = (2*11+6**2)/4096**2
    return dict(probability=float(hits**2), error=two.error, size=6*size,
                mean_work=[net-net_error, net+net_error], switch_error=switch_error,
                bounds=[max(0., float(max(0., hits-two.error)**2)-switch_error),
                        min(1., float((hits+two.error)**2)+switch_error)],
                total=float(np.linalg.norm(two.state)**2))


def compare(steps=4, cap=4):
    book, _ = paths.prepare()
    result = []
    for side, (b, receipt) in enumerate(setups(book)):
        result.append(dict(root=book.tips[side][0], static=b.static.tolist(), receipt=receipt,
                           activation=2*bath.G, negative=evolve(b, steps, cap, True),
                           positive=evolve(b, steps, cap, False)))
    return dict(manifest_sha256=bath.source.waves.step.PIN, steps=steps, cap=cap, banks=result)


if __name__ == "__main__":
    print(json.dumps(compare(), indent=2, allow_nan=False))
