"""Infer a second detector and a lowest-line success rate from exchange data."""

from dataclasses import replace
from itertools import product
import json

import numpy as np
from scipy.sparse import eye, kron
from scipy.sparse.linalg import expm_multiply

from ..joint_price import bath, ground, supplier
from ..lift import paths
from . import fork, receiver, release, spectrum


def predict(exchange, negative, positive, floor):
    """Use the range of odd winding probabilities, allowing either endpoint label."""
    values = [p*x+(1-p)*y for p, x, y in product(exchange, negative, positive)]
    return dict(arrivals=[min(values), max(values)],
                cheap_success=[(1-exchange[1])*floor, 1-exchange[0]])


def joint(book, side, booking):
    """Propagate all four internal amplitudes on the finite oscillator basis.

    Compute the winding by walking the six links in placement order. No
    conditional probabilities or separate symmetric-sector fits enter here.
    """
    data = fork.junction(book, side)
    a, b = book.routes[side][0]
    word = paths.track(paths.track(a, b)[0], a)[0]
    spin = np.linalg.matrix_power(fork.passage(data, word, True), receiver.REPEATS)
    # HB -> AB -> AH -> AC -> HC -> BC -> HB. Use the same hardware as
    # the commanded route, starting with the charge at H, without parking at A.
    cycle, _ = fork.branch(data, data.h, (0, 1, 2, 0, 1, 2), park=False)
    frame = ground.subspace(replace(booking, positions=release.STATES[:, :2]), 4)
    h = release.contact(booking, frame, 4, False).matrix
    size = h.shape[0]//6
    cross = np.zeros((6, 6))
    cross[0, 5] = 1.
    correction = -bath.G*kron(kron(cross, eye(size)), cycle-np.eye(4))
    full = kron(h, eye(4))+correction+correction.conj().T
    initial = np.zeros((full.shape[0], 3), complex)
    for k, basis in enumerate(fork.AXES):
        v = np.linalg.eigh(basis)[1][:, -1]
        initial[:4, k] = np.kron(spin @ v, v)
    out = expm_multiply(-2j*full.tocsr(), initial)
    return float(np.linalg.norm(out.reshape(6, size, 4, 3)[3])**2/3)


def experiment():
    graph, fixture = paths.prepare()
    measured = receiver.compare((graph, fixture))
    result = []
    for side, (b, held) in enumerate(release.setups(graph)):
        signed = release.evolve(b, 4, 4, True)
        plain = release.evolve(b, 4, 4, False)
        high = spectrum.line(b, True)
        low = spectrum.line(b, False)
        launch = measured["banks"][side]["perpendicular"]
        # The lowest scan setting isolates only the symmetric winding sector.
        gate = low["debit"]["first_step"]*supplier.UNIT+supplier.BIN
        if gate >= high["interval"][0]-b.static[0]:
            raise ValueError("Both signs can reach the lower debit")
        predicted = predict(launch["interval"], signed["bounds"], plain["bounds"],
                            low["debit"]["success_floor"])
        # Independent check on the three product launches using the scalar of
        # the initial rotation calculated from the pulse trains.
        direct = [row[side]*signed["probability"]+(1-row[side])*plain["probability"]
                  for row in measured["forecasts"]]
        gap = np.array(high["debit"]["price"])-np.array(low["debit"]["price"])[::-1]
        result.append(dict(exchange=launch, opposite=measured["banks"][side]["parallel"],
                           held=held, signed=signed, plain=plain, high=high, low=low,
                           gap=gap.tolist(), predicted=predicted, pulse=direct,
                           simultaneous=joint(graph, side, b)))
    return dict(manifest_sha256=measured["manifest_sha256"], banks=result)


if __name__ == "__main__":
    print(json.dumps(experiment(), indent=2, allow_nan=False))
