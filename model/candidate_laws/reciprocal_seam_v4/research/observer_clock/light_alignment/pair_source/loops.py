"""Certify a finite real-field alternative with integer primal and dual witnesses."""

from itertools import pairwise, product
import json

import numpy as np
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import splu

from .....openwave.joint_field.first import source as base
from .....openwave.joint_field.vacuum import H
from . import source as s

SCALE = 2**27


def geometry():
    wiring = s.waves.wiring(False)
    chart = base.sphere_chart(f"level4-seed{base.SEED}", "registered", *base.archive(4))
    if set(chart.seams) != {tuple(sorted(e)) for e in wiring}:
        raise ValueError("Field and guide charts differ")
    owner = {x: j for j, x in enumerate(chart.owners)}
    endpoints = [owner[x] for e in chart.seams for x in e]
    size = len(chart.seams)
    d = csc_matrix((np.tile([1, -1], size), (np.repeat(np.arange(size), 2), endpoints)),
                   shape=(size, len(owner)), dtype=np.int64)
    faces = [(i, f, sign) for f, column in enumerate(chart.curl)
             for i, sign in column.items()]
    rows, cols, signs = zip(*faces, strict=True)
    curl = csc_matrix((signs, (rows, cols)), shape=(size, chart.faces), dtype=np.int64)
    if (d.T @ curl).nnz or curl.shape[1]-1 != size-len(owner)+1:
        raise ValueError("Wrong boundary or cycle count")
    return chart, d[:, 1:], curl[:, 1:]


def route(chart, fields):
    edges = np.zeros(len(chart.seams), dtype=np.int64)
    for (a, b), value in fields.items():
        edges[chart.index[min(a, b), max(a, b)]] += value if a < b else -value
    return edges


def lattice_coordinates(matrix, target):
    factor = splu((matrix.T @ matrix).astype(float).tocsc())
    real = factor.solve(np.asarray(matrix.T @ target, dtype=float))
    if not np.all(np.isfinite(real)) or abs(real).max() > 1e4:
        raise ValueError("Unresolved field witness")
    return np.rint(SCALE*real).astype(np.int64)


def square(x):
    # The norm of the integer-scaled vectors can exceed a machine word.
    return sum(int(y)**2 for y in x)


def certify(chart, d, curl):
    paths = [route(chart, s.positions(None, -3, i, j))
             for i, j in product(range(len(s.LEFT)), range(len(s.RIGHT)))]
    sharp = np.column_stack(paths)
    gradient = d @ lattice_coordinates(d, sharp)
    feasible = SCALE*sharp-curl @ lattice_coordinates(curl, sharp)
    if (d.T @ (feasible-SCALE*sharp)).any():
        raise ValueError("Changed the charge placement")
    bills = []
    for field, probe in zip(feasible.T, gradient.T, strict=True):
        high = square(field)
        low = high-square(field-probe)
        bills.append([low, high])
    return np.array(bills, dtype=object).reshape(10, 6, 2), feasible


def rectangle(bills, i, j, k, l):
    a = bills[i, j]+bills[k, l]
    b = bills[i, l]+bills[k, j]
    return a-b[::-1]


def wait(chart, d, initial):
    """Free evolution of the displacement from an otherwise identical blank."""
    data = [(i, f, sign) for f, column in enumerate(chart.curl)
            for i, sign in column.items()]
    rows, cols, signs = zip(*data, strict=True)
    curl = csc_matrix((signs, (rows, cols)), shape=(len(initial), chart.faces))
    areas = np.array(chart.areas, float)
    charge = d.T @ initial
    electric = initial.copy()
    flux = np.zeros(chart.faces)
    readings = []
    for stop in range(65):
        if max(abs(d.T @ electric-charge)) > 1e-10:
            raise ValueError("A free visit changed a charge")
        next_flux = flux-H*(curl.T @ electric)
        total = (electric @ electric + (flux/areas) @ next_flux)/s.UNIT
        if stop in (0, 1, 2, 8, 32, 64):
            readings.append(dict(stop=stop, electric=float(electric @ electric/s.UNIT),
                                 balance=float(total)))
        flux = next_flux
        electric = electric+H*(curl @ (flux/areas))
    return readings


def run():
    chart, d, curl = geometry()
    bills, fields = certify(chart, d, curl)
    end = rectangle(bills, 0, 0, 9, 5)
    adjacent = [rectangle(bills, i, j, i+1, j+1)
                for i, j in product(range(9), range(5))]
    voltage = sum((1 if a < b else -1)*(int(fields[chart.index[min(a, b), max(a, b)], 5])
                                       -int(fields[chart.index[min(a, b), max(a, b)], 0]))
                  for a, b in pairwise(s.LEFT))
    divisor = SCALE**2*s.UNIT
    sharp = route(chart, s.positions(None, -3, 9, 5))
    return dict(manifest_sha256=s.waves.step.PIN, owners=len(chart.owners),
                seams=len(chart.seams), faces=chart.faces, divisor=divisor,
                intervals=bills.tolist(), rectangle=end.tolist(),
                sharp=wait(chart, d, sharp.astype(float)),
                prepared=wait(chart, d, fields[:, -1]/SCALE),
                voltage_prediction=6*voltage/(SCALE*s.UNIT),
                resolved=sum(int(lo > 0 or hi < 0) for lo, hi in adjacent),
                adjacent=[z.tolist() for z in adjacent])


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
