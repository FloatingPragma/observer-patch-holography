"""Use the debit for a second held pair to calibrate a local voltage."""

from itertools import product
from math import exp, sin

import numpy as np

from ..joint_price import bath, supplier
from ..pair_source import loops

# Arrows follow the chart. Reserve the last probe for an independent prediction.
LINKS = ((1192, 1236), (1210, 1211), (1194, 1205))
BITS = np.array(list(product((0, 1), repeat=2)))
# A unitary displacement of any single full write has at least this vacuum weight.
SUCCESS = exp(-bath.CHI*bath.J**2/sin(1/20))
TRIALS = 128
HELD_TRIALS = 2**17


def bracket(d, curl, columns):
    """Primal and dual witnesses. Every intermediate integer remains in range."""
    feasible = loops.SCALE*columns-curl @ loops.lattice_coordinates(curl, columns)
    gradient = d @ loops.lattice_coordinates(d, columns)
    if (d.T @ (feasible-loops.SCALE*columns)).any():
        raise ValueError("Voltage calibration changed the prepared sources")
    result = []
    for field, probe in zip(feasible.T, gradient.T, strict=True):
        high = loops.square(field)
        low = high-loops.square(field-probe)
        result.append((low, high))
    return np.array(result, dtype=object)


def meter(price):
    """All possible readouts at the first successful nonnegative register setting."""
    low, high = price
    if low > 0:
        return supplier.scan(low, high, low+1/20, SUCCESS)
    if not high < 0 < low+1/20-supplier.BIN:
        raise ValueError("A refund or higher line is unresolved")
    # At zero incoming step the register gains energy. Keep the same bin width.
    n = int(np.floor(np.nextafter(-high/supplier.BIN, -np.inf)))
    m = int(np.floor(np.nextafter((supplier.BIN-low)/supplier.BIN, np.inf)))
    return dict(first_step=0, final_bins=[n, m], success_floor=SUCCESS,
                price=supplier.debit((0, n), (0, m)).tolist())


def decode(negative, positive):
    """A signed difference cancels the cost of the probe itself."""
    return (np.asarray(positive)-np.asarray(negative)[::-1])/(4*bath.CHI*bath.J)


def calibrate():
    chart, d, curl = loops.geometry()
    locations = [chart.index[pair] for pair in LINKS]
    occupied = {i for link in bath.LINKS for i in link}
    if any(occupied.intersection(pair) for pair in LINKS):
        raise ValueError("A probing pair could collide with the source")
    held = np.column_stack([loops.route(chart, bath.source.positions(None, -bath.J, i, j))
                            for i, j in BITS])
    columns = [held]
    for address in locations:
        probe = np.zeros((len(chart.seams), 1), dtype=np.int64)
        probe[address] = bath.J
        columns.extend([held-probe, held+probe])
    bills = bracket(d, curl, np.column_stack(columns)).reshape(7, 4, 2)
    debits = bills[1:]-bills[0, :, ::-1]
    unit = bath.CHI/loops.SCALE**2
    probes = []
    for k, address in enumerate(locations):
        prices = []
        windows = []
        for j in range(len(BITS)):
            intervals = []
            for block in (2*k, 2*k+1):
                price = np.asarray(debits[block, j], float)*unit
                intervals.append(meter(np.nextafter(price, [-np.inf, np.inf])))
            negative, positive = intervals
            prices.append(intervals)
            windows.append(decode(negative["price"], positive["price"]))
        probes.append(dict(link=LINKS[k], index=int(address), intervals=prices,
                           volts=np.array(windows).tolist()))
    static = np.asarray(bills[0], float)*unit
    loading = []
    for (low, high), path in zip(static, held.T, strict=True):
        length = int(path @ path)/bath.J**2
        loading.append(supplier.scan(low, high, low+1/20, SUCCESS**length))
    missing = sum((1-row["success_floor"])**HELD_TRIALS for row in loading)
    return dict(probes=probes, static=static.tolist(), held=loading,
                success=SUCCESS, miss_ceiling=24*(1-SUCCESS)**TRIALS+missing)
