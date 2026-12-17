"""Predict the exchange port from single-pulse records and replay it on a paid line."""

import json
from math import log, sqrt

import numpy as np

from ..joint_price import bath, ground, supplier
from ..lift import paths, pilot, turn
from . import fork, reserve

REPEATS = 11
SHOTS = 2**15
SEED = 12041189
# Two junctions, three primary inputs, perpendicular or parallel memory controls.
RADIUS = sqrt(log(2*12/.01)/(2*SHOTS))


def forecast(book, axes):
    """Both groups predict the two-particle experiment before any exchange data."""
    nested = pilot.predict(book, axes)[1]
    result = []
    for row in nested:
        if row["copies"] != REPEATS:
            raise ValueError("A different command count is needed")
        scalar = 1-2*row["transfer"]
        result.append((2+scalar**2)/3)
    return result


def unmarked(data, routes, enabled):
    """Check that the label action is the same at both ends in the carried frame."""
    results = []
    for start, (a, b) in zip((data.h, data.a), routes, strict=True):
        inner, _ = paths.track(a, b)
        word, peak = paths.track(inner, a)
        spin = np.linalg.matrix_power(fork.passage(data, word, enabled), REPEATS)
        if start == data.a:
            spin = data.link[data.a, data.h] @ spin @ data.link[data.h, data.a]
        relative, extra = fork.compare(data, start, enabled)
        results.append((spin, relative, max(peak, extra)))
    for i in (0, 1):
        np.testing.assert_allclose(results[0][i], results[1][i], atol=1e-12, rtol=0)
    # One switch to the suspended setting, two source changes, two conditional
    # steps, six spoke contacts and restoration of the paid setting.
    steps = REPEATS*len(word)+12
    budget = reserve.allowance(max(z[2] for z in results), steps)
    return results[0][0], results[0][1], budget


def rates(spin, relative):
    """Prepare equal inputs, rotating only the primary before the other is opened."""
    values = []
    for axis in fork.AXES:
        label = np.linalg.eigh(axis)[1][:, -1]
        both = np.kron(spin @ label, label)
        values.append(float(np.linalg.norm(both-relative @ both)**2/4))
    return np.array(values)


def acquire(book, side, enabled, rng):
    data = fork.junction(book, side)
    spin, relative, budget = unmarked(data, book.routes[side], enabled)
    row = rates(spin, relative)
    if min(row) < -1e-12 or max(row) > 1+1e-12:
        raise ValueError("Invalid interference probabilities")
    sample = rng.binomial(SHOTS, np.clip(row, 0, 1))
    # Bound the change in any port probability by the norm error in the spinor.
    systematic = 4e-6*(budget["steps"]-12)+budget["error"]
    radius = RADIUS+systematic
    rate = float(sample.mean()/SHOTS)
    return dict(order=[data.h, data.a, data.b, data.c, data.mate],
                individual=row.tolist(), mean=float(row.mean()), work=budget,
                systematic=systematic, counts=sample.tolist(),
                interval=[max(0., rate-radius), min(1., rate+radius)])


def compare(prepared=None):
    book, fixture = paths.prepare() if prepared is None else prepared
    pilots = [forecast(book, axes) for axes in pilot.tables(book, fixture)]
    field = bath.field()
    rng = np.random.default_rng(SEED)
    bills = supplier.initial(field)
    banks = []
    for side in range(2):
        booking = bath.booking(field, (side,))
        if max(booking.static) >= reserve.MAX_STATIC:
            raise ValueError("Initial holding price exceeds the reserve proof")
        line = ground.solve(booking, 10, 5)
        debit = supplier.bank(line)
        total = np.asarray(bills["price"])+debit["price"]
        banks.append(dict(activation=debit, total=total.tolist(),
                          perpendicular=acquire(book, side, True, rng),
                          parallel=acquire(book, side, False, rng)))
    return dict(manifest_sha256=bath.source.waves.step.PIN, shots=SHOTS,
                radius=RADIUS, forecasts=pilots, held=bills, banks=banks)


if __name__ == "__main__":
    print(json.dumps(compare(), indent=2, allow_nan=False))
