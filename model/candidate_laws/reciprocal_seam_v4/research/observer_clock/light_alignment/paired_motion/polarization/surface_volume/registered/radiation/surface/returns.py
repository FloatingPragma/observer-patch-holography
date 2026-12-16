"""Check both holder histories and the slow electric response on periodic controls."""

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import cg

from .. import exterior, load, read
from . import plate, sphere


def measured(chart, gates):
    return {key: np.array(load.history(chart, gates, key), float)/3 for key in read.LOAD}


def histories(sheet, stops):
    """C_t−C_{t−1} = −D S_t on seams. Evolve S_t on faces."""
    area = sheet.area[:, None]
    prev = np.zeros_like(sheet.current)
    now = sheet.current/area
    result = [np.eye(2)]
    for _ in range(stops):
        result.append(result[-1]-sheet.current.T @ now/9)
        now, prev = 2*now-prev-(sheet.lap @ now)/(9*area), now
    return np.array(result)


def solve(sheet, rate):
    if rate < 0:
        raise ValueError("Negative memory rate")
    operator = sheet.lap
    if rate:
        operator = operator+sparse.diags(rate*sheet.area)
    u = np.zeros_like(sheet.current)
    for k in range(2):
        u[:, k], status = cg(operator, sheet.current[:, k], rtol=2e-13, maxiter=3000)
        if status:
            raise ValueError("Resolve the potential before using it")
    u -= (sheet.area @ u)/sum(sheet.area)
    if np.linalg.norm(operator @ u-sheet.current) > 2e-11:
        raise ValueError("Check both signed equations")
    return u


def response(sheet, rate=0.):
    """Polarize the resolvent difference, including its limit at zero."""
    a = solve(sheet, rate)
    b = a if not rate else solve(sheet, 2*rate)
    gram = a.T @ (sheet.area[:, None]*b)
    return {key: float(sign @ gram @ sign) for key, sign in read.LOAD.items()}


def compare(side, patch, records, volume):
    sheet = plate.extend(patch, side, volume=volume)
    y = histories(sheet, 3)
    for key, sign in read.LOAD.items():
        if np.max(abs(y @ sign-records[key])) > 1e-11:
            raise ValueError("Exterior changed a known electric history")
    return response(sheet)


def memory(sheet, rate=1/256, count=1152):
    """Two memory settings on the same rounded gate readings."""
    data = histories(sheet, count-1)
    roots = [np.exp(-2*np.arcsinh(np.sqrt(k*rate)/6)) for k in (1, 2)]
    result = {}
    for key, sign in read.LOAD.items():
        samples = np.round(sign @ data @ sign, 8).tolist()
        a, b = [exterior.filtered(samples, sum(abs(k) for k in sign), z, 1e-8)
                for z in roots]
        result[key] = ((a["value"]-b["value"])/rate, (a["radius"]+b["radius"])/rate)
    return result


def report():
    chart, gates, patch = plate.apparatus()
    records = measured(chart, gates)
    for side in (32, 48, 64):
        for volume in (False, True):
            result = compare(side, patch, records, volume)
            print(side, "layered" if volume else "plate", result, flush=True)
    print("sphere mean exponent bound", sphere.mean_bound(202))
    for name, sheet in (
        ("plate", plate.extend(patch, 32)),
        ("layered", plate.extend(patch, 32, volume=True)),
        ("sphere", sphere.build(5, patch)),
        ("ballots", sphere.build(5, patch, 2026120202)),
    ):
        rows = memory(sheet)
        direct = response(sheet, 1/256)
        for key, (value, err) in rows.items():
            if abs(direct[key]-value) > err:
                raise ValueError("Check finite memory bound")
        print(name, {k: (float(y), float(dy)) for k, (y, dy) in rows.items()})


if __name__ == "__main__":
    report()
