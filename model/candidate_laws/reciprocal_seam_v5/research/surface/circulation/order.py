"""Compare signed pulse order with independent triangle work on the same pair of mouths."""

from itertools import combinations

import numpy as np

from .... import spheres
from .....reciprocal_seam_v4 import delivery
from ...holography.band import orientation as band
from ...holography.band.bridge import passage, turn
from ..dipole import pair
from . import axes

N = 2**32
RISK = 1e-10
RADIUS = np.sqrt(np.log(2/RISK)/(2*N))+1e-11
FORWARD = np.array([25+band.ORDERS.index(edge) for edge in axes.clock.CELL_SEAMS])
REVERSE = 25+np.array(band.REVERSE)[FORWARD-25]


def gain():
    g = 1/np.sqrt(5)
    z = np.expm1(1j*np.pi/6)
    tr = 5+2*(z+z.conjugate())+z*z*(1+g)**2/4+z.conjugate()**2*(1-g)/2
    return (tr.conjugate()*z*z).real*(1+g)*np.sqrt(1-g*g)/100


def openings():
    pair.bridge()
    board = spheres.preparation(1)
    owners = [0, 16]
    slots = [0, int(board["reverse"][0, 0])]
    return [passage.paired_chart(passage.table(), board["mouths"], owners[::s], slots[::s])
            for s in (1, -1)]


def detector(word):
    """All joint plus and arrival probabilities, reconstructed from the issued operations."""
    table, permutations, _ = band.calibration()
    charts, pulses = delivery.operator_state_tables()
    blades = np.array([np.array(b, complex) for _, b in delivery.probe_blades()])
    raw = pulses @ charts[word]
    corrected = charts[word].conj().T @ raw
    p = delivery.detect(corrected, turn.transfer_probability(), blades)[:, band.IMAG]
    if np.max(abs(p-table[word][:, band.IMAG, 1]/2)) > 1e-11:
        raise ArithmeticError("Arrival or code calibration")
    return p, permutations[word]


def signed(probability):
    return band.SIGN*(probability[FORWARD]-probability[REVERSE])


def fit(two):
    """Use only the first two oriented links, (0,1) and (0,5)."""
    turns = np.array([r for _, r in axes.turns()])
    predicted = gain()*(axes.AXES[:2] @ turns)
    separation = min(np.max(abs(a-b)) for a, b in combinations(predicted, 2))
    if separation <= 4*RADIUS:
        raise ArithmeticError("Unresolved rotation")
    matches, = np.where(np.max(abs(predicted-two), axis=(1, 2)) <= 2*RADIUS)
    if len(matches) != 1:
        raise ValueError("Pulse order incompatible with a proper turn")
    return turns[matches[0]], float(separation)


def read(word):
    p, held = detector(word)
    rng = np.random.default_rng([2026120113, 76, word])
    # Each setting has three outcomes. Keep arrivals without plus and failed deliveries.
    counts = rng.multinomial(N, np.stack((p, .5-p, np.full_like(p, .5)), axis=-1))
    sample = counts[:, :, 0]/N
    contrast = signed(sample)
    frame, separation = fit(contrast[:2])
    if not np.allclose(axes.RAYS @ frame, axes.RAYS[held], rtol=0, atol=1e-12):
        raise ArithmeticError("Wrong pointed chart")
    prediction = gain()*(axes.AXES @ frame)
    ordered = np.max(abs(contrast[2:]-prediction[2:]))
    singles = band.SIGN*(sample[1:25:2]-sample[2:25:2])
    forecast = band.GAIN/2*(axes.RAYS @ frame)
    error = np.max(abs(singles-forecast))
    if max(error, ordered) > 2*RADIUS or np.max(abs(singles+forecast)) <= 2*RADIUS:
        raise ArithmeticError("Order or parity control")
    return frame, dict(word=word, separation=separation, ordered=float(ordered),
                       single=float(error), tolerance=float(2*RADIUS),
                       misses=int(counts[:, :, 2].sum()))


def compare(current, where, frame):
    readings, paid = axes.probes(where, current)
    inferred = axes.decode(readings, axes.AXES @ frame)
    direct = current @ axes.AXES @ frame
    if np.max(abs(direct-inferred)) > 1e-10:
        raise ArithmeticError("Unrecovered voltage")
    return inferred, paid


if __name__ == "__main__":
    for chart in openings():
        print(read(chart))
