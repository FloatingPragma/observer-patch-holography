"""One funded bridge, the held reference and the original signed detector."""

import json
from collections import defaultdict

import numpy as np
from scipy.linalg import expm

from ... import cell, delivery
from ...dynamics import RATE, PHASE_DENOMINATOR
from ....reciprocal_seam.electric import CHARGE_THIRDS
from ....reciprocal_seam.coupled.electric_audit import operator_state_tables


def paid(a, b, f, level):
    next_f = f + CHARGE_THIRDS[b] - CHARGE_THIRDS[a]
    next_level = level + f * f - next_f * next_f
    if next_level not in range(10):
        return a, b, f, level
    return b, a, next_f, next_level


def launch(n=2, level=9):
    """Exact finite orbit per arm. A refused exchange fixes the input."""
    columns = []
    for i, held in zip(cell.LABELS, cell.reference_prices(), strict=True):
        src = (i, 0, 0, level)
        dst = paid(*src)
        assert paid(*dst) == src
        h = np.diag(
            [(f * f + b + held) / PHASE_DENOMINATOR for _, _, f, b in (src, dst)]
        )
        if src != dst:
            h += RATE * np.array([[1, -1], [-1, 1]])
        columns.append(expm(-1j * n * h)[:, 0])
    return np.array(columns).T


def sectors(copy=False):
    """Group all 13 within-block transitions by unread residual records."""
    masks = defaultdict(lambda: np.zeros((5, 5)))
    for i in cell.LABELS:
        left, right, f, b = paid(i, 0, 0, 9)
        assert (left, right) == (0, i)
        for k in cell.LABELS:
            if (i <= 3) != (k <= 3):
                continue
            a, z, f_out, b_out = paid(0, k, f, b)
            drive = CHARGE_THIRDS[i] - CHARGE_THIRDS[k]
            assert (a, z) == (k, 0) and drive == -f_out
            assert b_out + f_out * f_out == 9
            masks[f_out, b_out, drive, b if copy else None][k - 1, i - 1] = 1
    return dict(masks)


def read(turn, amplitudes, blades, copy=False):
    """Trace terminal residual sectors, retaining all attempts."""
    masks = sectors(copy)
    columns = turn * amplitudes
    assert np.max(abs(columns * (1 - sum(masks.values())))) < 1e-13
    plus = 0
    for mask in masks.values():
        block = columns * mask
        mass = np.sum(abs(block) ** 2, axis=(-2, -1)) / 5
        identity = np.trace(block, axis1=-2, axis2=-1) / 5
        blade = np.einsum("bij,...ji->...b", blades, block) / 5
        plus += mass[..., None] / 2 + (identity.conj()[..., None] * blade).imag
    assert -1e-12 < plus.min() and plus.max() < 1 + 1e-12
    return plus


def run():
    hold, arrival = launch()
    corrected = arrival * np.exp(2j * cell.reference_prices() / PHASE_DENOMINATOR)
    np.testing.assert_allclose(
        corrected, np.exp(-2j * 9 / PHASE_DENOMINATOR), atol=1e-13, rtol=0
    )
    charts, trials = operator_state_tables()
    charts = np.asarray(charts)
    raw = trials @ charts[:, None]
    arms = raw, charts.conj().transpose(0, 2, 1)[:, None] @ raw
    blades = np.asarray([np.asarray(b, complex) for _, b in cell.probe_blades()])
    table = delivery.parent()
    full = np.stack([read(t, corrected, blades) for t in arms], axis=-1)
    c = delivery.CHART

    def panel(a, copy):
        p = np.stack([read(t[c], a, blades, copy) for t in arms], axis=-1)
        return dict(**delivery.strengths(p), max_shift=float(np.max(abs(p - table[c]))))

    marks = cell.Q[:, None] ** 2 == cell.Q[None, :] ** 2
    return dict(
        table_sha256=delivery.TABLE_HASH,
        probabilities=full.size,
        max_error=float(np.max(abs(full - table))),
        absence_max=float(np.max(abs(hold) ** 2)),
        bell=cell.probabilities(corrected, np.ones((5, 5)))["pass_joint"],
        bell_with_copy=cell.probabilities(corrected, marks)["pass_joint"],
        chart=c,
        paid=delivery.strengths(full[c]),
        no_held_correction=panel(arrival, False),
        copied_arrival_reserve=panel(corrected, True),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
