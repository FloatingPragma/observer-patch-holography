"""Measure how much of a charged pulse survives slow surface response."""

import json
from fractions import Fraction as F

import numpy as np
from flint import fmpz_mat

from . import bath, read


def network(chart, gates):
    inside, injection = bath.incidence(chart, gates, False)
    full, _ = bath.incidence(chart, gates, True)
    lap = inside @ inside.T
    exposed = (full @ full.T)-lap
    if not np.array_equal(exposed, np.diag(exposed.diagonal())):
        raise ValueError("Check exposed links")
    return lap, np.diag(exposed), inside @ injection, np.array(chart.area)


def potentials(operator, current, ground):
    """Exact static potential, optionally grounding one face of a closed sheet."""
    matrix = fmpz_mat(operator[ground:, ground:].astype(int).tolist())
    rhs = fmpz_mat(current[ground:].astype(int).tolist())
    solve = matrix.solve(rhs)
    values = np.array([[F(str(solve[i, k])) for k in range(solve.ncols())]
                       for i in range(solve.nrows())], dtype=object)
    if ground:
        values = np.vstack((np.zeros((1, values.shape[1]), int), values))
    if not np.array_equal(operator.astype(int) @ values, current):
        raise ValueError("Check all static equations including the grounded row")
    return values


def certify(chart, gates):
    lap, rim, current, _ = network(chart, gates)
    rim = rim.astype(int)
    current = current.astype(int)
    free = potentials(lap, current, 1)
    fixed = potentials(lap+np.diag(rim), current, 0)
    out = {}
    for key, sign in read.LOAD.items():
        p = free @ sign
        r = current @ sign
        mean = (rim @ p)/int(sum(rim))
        trace = rim @ ((p-mean)**2)
        norm = sum(s*s for s in sign)
        drop = [r @ p, r @ (fixed @ sign)]
        out[key] = dict(variance=trace, static=[(norm-cost)/12 for cost in drop],
                        range=max(p[rim > 0])-min(p[rim > 0]))
    return out


def response(chart, gates, length, v):
    """Eliminate identical paths to a reflected copy, then use parity blocks."""
    if v <= 0 or length < 1:
        raise ValueError("Use positive probing rate and length")
    lap, rim, current, area = network(chart, gates)
    # Interior path nodes have area one. Avoid large hyperbolic functions.
    angle = 2*np.arcsinh(np.sqrt(v)/2)
    a = np.tanh(length*angle/2)
    result = np.zeros((2, 2))
    for decay in (a, 1/a):
        load = np.sqrt(v+v*v/4)*decay-v/2
        matrix = lap+np.diag(load*rim+v*area)
        result += current.T @ np.linalg.solve(matrix, current)/2
    return {key: sign @ result @ sign for key, sign in read.LOAD.items()}


def ended(chart, gates, length, v, grow_all):
    """Cap each exposed seam with an independent path of new faces."""
    if length < 1 or v <= 0:
        raise ValueError("Check probe")
    lap, rim, current, area = network(chart, gates)
    angle = 2*np.arcsinh(np.sqrt(v)/2)
    long = np.sqrt(v+v*v/4)*np.tanh((length+.5)*angle)-v/2
    growing = rim.copy()
    if not grow_all:
        growing[:] = 0
        growing[np.flatnonzero(rim)[0]] = 1
    shift = long*growing+(v/(1+v))*(rim-growing)
    matrix = lap+np.diag(shift+v*area)
    result = current.T @ np.linalg.solve(matrix, current)
    return {key: sign @ result @ sign for key, sign in read.LOAD.items()}


def filtered(samples, norm, z, error):
    """Read R(v) by weighting consecutive signed electric differences."""
    if not 0 < z < 1 or error < 0 or not len(samples):
        raise ValueError("Check memory, records and error")
    scale = z**np.arange(len(samples))
    radius = norm*np.sqrt(1.5)*z**len(samples)+error*(1-z**len(samples))
    return dict(v=9*(1-z)**2/z, value=norm-(1-z)*(scale @ samples), radius=radius)


def run():
    chart, gates, source, digest = read.apparatus()
    measurements = certify(chart, gates)
    records = []
    for k in (3, 6, 9, 12):
        v = float(4**-k)
        length = 2**(k+5)
        values = response(chart, gates, length, v)
        records.append(dict(length=length, scale=v, response=values,
                            one=ended(chart, gates, length, v, False),
                            all=ended(chart, gates, length, v, True)))
    return dict(manifest=source["manifest"], flux_sha256=digest, gates=gates,
                rim_links=int(sum(network(chart, gates)[1])),
                exact=measurements, comparisons=records)


if __name__ == "__main__":
    print(json.dumps(run(), default=str, allow_nan=False))
