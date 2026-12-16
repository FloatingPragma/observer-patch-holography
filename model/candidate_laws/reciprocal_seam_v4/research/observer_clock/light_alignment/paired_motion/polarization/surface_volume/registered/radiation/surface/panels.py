"""Infer a signed AB change independently on the two expanded exterior panels."""

import numpy as np
import sympy as sy

from ..........openwave.row_26 import q_exterior, q_snapshot
from . import certificate, plate, returns

# Pivot supports suggested by a numerical linear program. Exact verification below.
OMIT = ((5, 7, 10, 13, 29, 30, 31), (4, 8, 13, 15, 16, 19, 31))
JOINT = (1, 2, 3, 4, 5, 8, 10, 13, 14, 15, 16, 22, 23, 26, 27,
         28, 30, 33, 34, 37, 46, 51, 53, 62, 63, 64, 66, 68, 71)


def setup():
    chart, kicks, panels = q_exterior.apparatus()
    gates = (kicks[1], q_exterior.q.CLOCK)
    patch = plate.unfold(chart, gates)
    design = q_snapshot.design(chart, kicks, panels[0]+panels[1])
    return patch, design, kicks, panels


def weights(design, support):
    """Primal and matching worst-case ambiguity for arbitrary real nuisance amplitudes."""
    if design.cols != 29 or len(support) != 29:
        raise ValueError("Check launch rank")
    selected = design[list(support), :]
    target = 4*sy.eye(29)[:, 27]
    inverse = selected.inv(method="DM")
    weights = inverse.T*target
    witness = inverse*weights.applyfunc(sy.sign)
    norm = sum(map(abs, weights))
    if (selected.T*weights != target or not all(weights)
            or max(map(abs, design*witness)) != 1 or target.dot(witness) != norm):
        raise ValueError("Check current isolation and dual bound")
    return norm, weights, witness


def readers(design):
    for i, omit in enumerate(OMIT):
        keep = [j for j in range(36) if j not in omit]
        yield keep, weights(design[36*i:36*i+36, :], keep)
    yield JOINT, weights(design, JOINT)


def propagate(patch, kicks, panels, volume, side=48):
    """Check all 29 columns on a complete continuation by direct face differences."""
    sheet = plate.extend(patch, side, volume=volume)

    def locate(dart):
        x, y = patch.darts[dart]
        return sheet.group[(x+side//2)*side+y+side//2]

    taps = panels[0]+panels[1]
    a = [locate(d) for d in taps]
    b = [locate(d[::-1]) for d in taps]
    sources = kicks+[q_snapshot.AB, q_snapshot.CD]
    face = np.zeros((len(sheet.area), len(sources)))
    for k, dart in enumerate(sources):
        face[locate(dart), k] -= 6
        face[locate(dart[::-1]), k] += 6
    face /= sheet.area[:, None]
    prev = np.zeros_like(face)
    data = []
    for _ in range(11):
        data.append(face[a]-face[b])
        face, prev = 2*face-prev-(sheet.lap @ face)/(9*sheet.area[:, None]), face
    columns = [row[:, :9] for row in data[-1:-4:-1]]
    columns.append(sum(data)[:, -2:]*np.array([4, -4])/54)
    return np.column_stack(columns), returns.response(sheet, 1/256)


def report():
    patch, design, kicks, panels = setup()
    for _, (gain, _, _) in readers(design):
        print("charge error gain", float(gain))
    certificate.report(patch)
    for volume in (False, True):
        table, response = propagate(patch, kicks, panels, volume)
        print("layered" if volume else "plate", response,
              "early discrepancy", np.max(abs(table-np.array(design, float))))


if __name__ == "__main__":
    report()
