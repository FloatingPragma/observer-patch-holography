"""A minimal inventory change on four holders, kept separate from the law."""

from itertools import permutations
import json
from math import sqrt

import numpy as np
from scipy.linalg import expm

from model.executable_model import carrier
from model.experiments.joined_seam.current_epoch import oriented_cell_frames

from ...dynamics import RATE, WORK_PER_PHASE, PHASE_DENOMINATOR
from ...source import check_chart

# The five alternatives are empty, then one double at centre, leaf 1, 2, or 3.
# Fill every remaining holder with a different colour. The rows list changes
# in outward electric flux at the centre. All entries have the same exterior.
WRITES = np.array([(0, 0, 0), (-1, -1, -1), (3, -1, -1), (-1, 3, -1), (-1, -1, 3)])


def operator(mobile):
    empty = np.eye(5)[0]
    occupied = np.array([0, 1, 1, 1, 1]) / 2 if mobile else np.eye(5)[1]
    return np.eye(5) - np.outer(empty - occupied, empty - occupied)


def compare(mobile, background):
    if sum(background):
        raise ValueError("Unbalanced empty centre")
    e = WRITES + background
    price = np.sum(e**2, axis=1) / PHASE_DENOMINATOR
    x = operator(mobile)
    h = np.diag(price) + RATE * (np.eye(5) - x)
    v = np.eye(5)[0]
    banks = []
    for n in (0, 1, 2, 4, 13):
        z = expm(-1j * n * h) @ v
        p = abs(z) ** 2
        sign = float(np.vdot(z, x @ z).real)
        field = WORK_PER_PHASE * float(p @ price)
        exchange = WORK_PER_PHASE * RATE * (1 - sign)
        if abs(field + exchange - WORK_PER_PHASE * (price[0] + RATE)) > 1e-12:
            raise ArithmeticError("Unbalanced isolated reaction")
        banks.append(
            dict(
                count=n,
                probabilities=p.tolist(),
                writes=(p @ WRITES).tolist(),
                sign=sign,
                field=field,
                reaction=exchange,
            )
        )
    return dict(
        placements="all" if mobile else "centre",
        background=list(background),
        reports=banks,
    )


def expanded():
    """Independent colour orientations in the original seven-label alphabet."""
    yield (0, 0, 0, 0), 0, 1.0
    for k in range(4):
        for order in permutations((1, 2, 3)):
            inversions = sum(a > b for j, a in enumerate(order) for b in order[j + 1 :])
            yield (
                order[:k] + (6,) + order[k:],
                k + 1,
                (-1) ** (inversions + k) / sqrt(6),
            )


def reset(mobile, background):
    """Swap, one electric comparison, swap back. Divide by the idle return."""
    x = operator(mobile)
    d = np.sum((WRITES + background) ** 2, axis=1)
    z = x @ (np.exp(-1j * (d - d[0]) / PHASE_DENOMINATOR) * x[:, 0])
    return dict(
        real=float(z[0].real),
        imag=float(z[0].imag),
        left_over=float(np.vdot(z[1:], z[1:]).real),
    )


def run():
    header = check_chart()
    if header["central_gateways"] != [16, 3, 4]:
        raise ValueError("Expected the central star in gateway order")
    mouths = {j // 12: i for i, j in carrier.federation(1).external if i < 12}
    ports = [mouths[j] for j in header["central_gateways"]]
    if oriented_cell_frames()[0][:, ports].det() >= 0:
        raise ValueError("The cyclic leaf orientation has changed")
    return dict(
        source=header,
        ports=ports,
        columns=["empty", "double_0", "double_16", "double_3", "double_4"],
        trials=[
            dict(**compare(m, b), full_echo=reset(m, b))
            for m in (False, True)
            for b in ((0, 0, 0), (0, 1, -1), (0, -1, 1))
        ],
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
