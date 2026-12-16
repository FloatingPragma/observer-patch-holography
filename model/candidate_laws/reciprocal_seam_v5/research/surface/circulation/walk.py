"""One lower moving on either side of the sealed Level 1 contact, with repeated offers."""

import numpy as np

from .... import dynamics as law
from ..dipole import clock, field, pair
from . import axes

STOPS = (1, 4, 16, 64)
TRIALS = 2**15
RISK = 1e-8
DURATION = 24
START = 3
END = 12


def registered():
    """Disjoint home attempts. On the occupied side each outgoing move has weight 1/60."""
    pair.bridge()
    for f in (-3, 0, 3):
        for inputs in ((5, 0), (0, 5)):
            moves = [t for t in law.write(*inputs, f) if t.left != inputs[0]]
            term, = moves
            if (abs(abs(term.amplitude)**2-.5) > 1e-14 or
                    term.flux != f+(3 if inputs[0] == 5 else -3)):
                raise ArithmeticError("Wrong movement probability")


def twist(q, vectors=axes.AXES):
    """Fourier transform of one local attempt, in row convention."""
    phase = np.exp(1j*(vectors @ q))
    m = np.eye(12, dtype=complex)*11/12
    m[field.LEFT, field.RIGHT] = phase/60
    m[field.RIGHT, field.LEFT] = phase.conj()/60
    return m


def joint(q, r, count):
    """Home 0 and home 16 can use independent local charts and probe pitches."""
    m = np.zeros((24, 24), dtype=complex)
    m[:12, :12] = np.linalg.matrix_power(twist(q), DURATION)
    m[12:, 12:] = np.linalg.matrix_power(twist(r), DURATION)
    m[:, [START, END]] = m[:, [START, END]].mean(axis=1, keepdims=True)
    return np.linalg.matrix_power(m, count)[START]


def paths():
    """Retain the complete internal electric records, the bridge and all terminal ports."""
    registered()
    rng = np.random.default_rng([2026120113, 73])
    stock = np.full(TRIALS, START, dtype=int)
    indices = np.arange(TRIALS)
    current = np.zeros((TRIALS, 2, 30), dtype=np.int16)
    bridge = np.zeros(TRIALS, dtype=int)
    for count in range(1, max(STOPS)+1):
        for _ in range(DURATION):
            # Summing the inactive empty-side choices is exact. Each selected pair
            # draws its own fair placement, including when nothing is transferred.
            draw = rng.integers(60, size=TRIALS)
            possible = indices[draw < 30]
            edges = draw[possible]
            here = stock[possible] % 12
            sign = field.INCIDENCE[here, edges].astype(int)
            live = sign != 0
            movers = possible[live]
            edges = edges[live]
            current[movers, stock[movers]//12, edges] += sign[live].astype(np.int16)
            stock[movers] += sign[live]*(field.RIGHT[edges]-field.LEFT[edges])
        move = ((stock == START) | (stock == END)) & (rng.integers(2, size=TRIALS) == 1)
        bridge[move] += np.where(stock[move] == START, 1, -1)
        stock[move] = START+END-stock[move]
        if count in STOPS:
            if not np.array_equal(bridge, stock >= 12):
                raise ArithmeticError("Bridge sign")
            yield count, stock.copy(), current.copy()


def check(count, stock, current, frame=None):
    duration = count*DURATION
    readings = current @ axes.AXES
    # Verify both reciprocal divergences, including entries and exits from each home.
    for side, mouth in enumerate((START, 0)):
        expected = (np.eye(12)[mouth]-np.eye(12)[stock % 12])*(stock[:, None]//12 == side)
        if not np.array_equal(current[:, side] @ field.INCIDENCE.T, expected):
            raise ArithmeticError("Incorrect port charge")
    worst = 0.
    # Per-real-coordinate Hoeffding radius for variables in [−1,1].
    tol = np.sqrt(2*np.log(2/RISK)/TRIALS)
    unit = np.eye(3)*6/np.sqrt(duration)
    for left, right in ((unit[0], unit[1]), (unit[1], unit[1]), (unit[2], -unit[2]),
                        (np.zeros(3), np.zeros(3))):
        phase = np.exp(1j*(readings[:, 0] @ left+readings[:, 1] @ right))
        prediction = joint(left, right, count)
        groups = [stock == i for i in range(24)]+[stock < 12, stock >= 12, stock >= 0]
        analytic = np.r_[prediction, prediction[:12].sum(), prediction[12:].sum(), prediction.sum()]
        error = np.array([np.mean(phase*mask) for mask in groups])-analytic
        worst = max(worst, abs(error.real).max(), abs(error.imag).max())
    if worst > tol:
        raise ArithmeticError("Missed terminal or phase counts")
    if frame is None:
        frame = np.eye(3)
    if np.max(abs(frame.T @ frame-np.eye(3))) > 1e-12:
        raise ValueError("Uncalibrated frame")
    displacement = readings[:, 0]+readings[:, 1] @ frame
    for pitch in unit:
        forecast = joint(pitch, frame @ pitch, count).sum()
        delta = np.exp(1j*(displacement @ pitch)).mean()-forecast
        worst = max(worst, abs(delta.real), abs(delta.imag))
    if worst > tol:
        raise ArithmeticError("Missed relative frame forecast")
    return dict(offers=count, right=float(np.mean(stock >= 12)), error=float(worst),
                mean_square=float(np.mean((displacement**2).sum(axis=1))),
                work=float(np.mean((current.astype(float)**2).sum(axis=(1, 2)))/2))


if __name__ == "__main__":
    from . import order
    relative, _ = order.read(order.openings()[0])
    for sample in paths():
        print(check(*sample, relative), flush=True)
