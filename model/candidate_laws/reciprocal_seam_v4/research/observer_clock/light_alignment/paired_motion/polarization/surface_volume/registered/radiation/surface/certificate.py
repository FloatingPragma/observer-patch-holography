"""Check a planar far field with integer currents and trial potentials."""

from collections import deque
from fractions import Fraction
from math import sqrt

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

from .. import read
from . import plate

UNIT = 2**35


def exact_flow(sheet, trial, rhs):
    """Repair integer rounding along a tree of merged faces. Verify every node."""
    a, b = sheet.group[sheet.i], sheet.group[sheet.j]
    flow = trial[a]-trial[b]
    residual = rhs.copy()
    np.subtract.at(residual, a, flow)
    np.add.at(residual, b, flow)
    links = [[] for _ in trial]
    for k, (x, y) in enumerate(zip(a, b, strict=True)):
        links[x].append((y, k, -1))
        links[y].append((x, k, 1))
    seen, order, queue = {0}, [], deque([0])
    while queue:
        x = queue.popleft()
        for y, k, sign in links[x]:
            if y not in seen:
                seen.add(y)
                order.append((x, y, k, sign))
                queue.append(y)
    for x, y, k, sign in reversed(order):
        flow[k] += sign*residual[y]
        residual[x] += residual[y]
    check = np.zeros_like(trial)
    np.add.at(check, a, flow)
    np.subtract.at(check, b, flow)
    if not np.array_equal(check, rhs):
        raise ValueError("Unbalanced integer flow")
    return flow


def bounds(sheet, side):
    """The two sparse solves only propose witnesses. All inequalities use integers."""
    group, i, j = sheet.group, sheet.i, sheet.j
    missing = 6-np.bincount(np.r_[i, j])
    if len(group) != side**2 or np.any(missing < 0):
        raise ValueError("Use an open triangular square")
    rim = np.bincount(group, weights=missing).astype(int)
    free = np.zeros_like(sheet.current)
    free[1:] = spsolve(sheet.lap[1:, 1:].tocsc(), sheet.current[1:])
    fixed = spsolve((sheet.lap+sparse.diags(rim, dtype=float)).tocsc(), sheet.current)
    x = np.arange(len(group))//side
    sizes = np.bincount(group)
    totals = np.bincount(group, weights=x).astype(int)
    spread = int(x @ x)-sum(Fraction(int(t)**2, int(n))
                            for t, n in zip(totals, sizes, strict=True) if t)
    answer = {}
    for key, sign in read.LOAD.items():
        rhs = (sheet.current @ sign).astype(np.int64)*UNIT
        candidates = [np.rint((pot @ sign)*UNIT) for pot in (free, fixed)]
        if any(not np.all(np.abs(c) < 4*UNIT) for c in candidates):
            raise ValueError("Check rounding range")
        q, p = [c.astype(np.int64) for c in candidates]
        flow = exact_flow(sheet, q, rhs)
        upper = sum(int(t)**2 for t in flow)
        lower = sum(2*int(b)*int(t)-int(h)*int(t)**2
                    for b, t, h in zip(rhs, p, rim, strict=True))
        lower -= sum(int(t)**2 for t in p[group[i]]-p[group[j]])
        moment = sum(int(k)*int(t) for k, t in zip(x[i]-x[j], flow, strict=True))
        error2 = 9*spread*(upper-lower)
        if not (0 < lower <= upper and error2 < moment**2):
            raise ValueError("First dipole component unresolved")
        answer[key] = dict(lower=Fraction(lower, UNIT**2), upper=Fraction(upper, UNIT**2),
                           centre=Fraction(moment, UNIT), radius2=error2/UNIT**2)
    return answer


def report(patch):
    result = bounds(plate.extend(patch, 64, periodic=False), 64)
    for key, row in result.items():
        print(key, "dipole", float(row["centre"]), "+/-", sqrt(row["radius2"]),
              "response", float(row["lower"]), float(row["upper"]))


if __name__ == "__main__":
    report(plate.apparatus()[2])
