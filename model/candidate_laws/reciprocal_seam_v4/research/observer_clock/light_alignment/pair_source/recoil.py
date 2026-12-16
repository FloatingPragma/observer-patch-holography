"""Excess field work of one sharp crossing relative to the next prepared minimum."""

from itertools import pairwise
import json

import numpy as np
from scipy.sparse.linalg import splu

from . import loops, source as s


def circulation_diagonal(curl):
    """Solve on the face chart with one redundant column removed."""
    factor = splu((curl.T @ curl).astype(float).tocsc())
    diagonal = np.empty(curl.shape[0])
    # Small blocks keep the inverse and the full seam projector out of memory.
    for i in range(0, curl.shape[0], 32):
        rows = curl[i:i+32].toarray().astype(float)
        diagonal[i:i+len(rows)] = np.sum(rows*factor.solve(rows.T).T, axis=1)
    return diagonal


def challenge(chart, d, fields, side, i, edge):
    a, b = edge
    seam = chart.index[min(a, b), max(a, b)]
    # A unit-current voltage control. The charge path data are absent.
    unit = np.zeros(len(chart.seams))
    unit[seam] = 1.
    potential = splu((d.T @ d).astype(float).tocsc()).solve(d.T @ unit)
    resistance = float((d @ potential)[seam])
    count = len(s.ARM[1-side])
    residuals = []
    forward = []
    for j in range(count):
        first = 6*i+j if side == 0 else 6*j+i
        last = first+(6 if side == 0 else 1)
        change = (3 if side == 0 else -3)*(1 if a < b else -1)
        for start, stop, delta in ((first, last, change), (last, first, -change)):
            field = fields[:, start].copy()
            field[seam] += delta
            next_field = fields[:, stop]
            if max(abs(d.T @ (field-next_field))) > 1e-11:
                raise ValueError("Transfer changed another source")
            residuals.append(float((field @ field-next_field @ next_field)/s.UNIT))
            if start == first:
                forward.append(float(field[seam]))
    return dict(link=edge, index=seam, resistance=resistance,
                forecast=9*(1-resistance)/s.UNIT, measured=residuals,
                received=forward)


def run():
    chart, d, curl = loops.geometry()
    bills, ticks = loops.certify(chart, d, curl)
    diagonal = circulation_diagonal(curl)
    rows = [challenge(chart, d, ticks/loops.SCALE, side, i, edge)
            for side, arm in enumerate(s.ARM) for i, edge in enumerate(pairwise(arm))]
    width = max((high-low)/loops.SCALE**2 for low, high in bills.reshape(-1, 2))
    bound = (6*np.sqrt(width)+2*width)/s.UNIT
    return dict(manifest_sha256=s.waves.step.PIN, trace=float(sum(diagonal)),
                bridges=int(np.sum(abs(diagonal) < 1e-12)), rank=curl.shape[1],
                face_predictions=[float(diagonal[row["index"]]*9/s.UNIT) for row in rows],
                records=rows, field_allowance=float(bound),
                max_discrepancy=max(abs(row["forecast"]-x)
                                    for row in rows for x in row["measured"]))


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
