"""A direct 27-detector readout with a bounded error per appointment."""

import numpy as np
import sympy as sy


def instant_panel(c, delta):
    # Start from the chart exterior, whose face-value increment is zero by convention.
    known = set()
    taps = []
    while len(known) < c.shape[1]:
        before = len(known)
        for i, row in enumerate(c):
            side = set(map(int, np.flatnonzero(row)))
            if len(side - known) == 1:
                known.update(side)
                taps.append(i)
        if len(known) == before:
            raise ValueError("A face has no path to the exterior")
    # Exact linear map from the 27 tapped changes to all the other changes.
    panel = sy.Matrix(c[taps].tolist())
    weights = sy.Matrix(c.tolist()) * panel.inv()
    if abs(panel.det()) != 1:
        raise ValueError("Nonintegral readout")
    w = np.array([[int(x) for x in row] for row in weights.tolist()], dtype=object)
    if not np.array_equal(delta[:, taps] @ w.T, delta) or not np.array_equal(
        w @ c[taps], c
    ):
        raise ValueError("Incomplete or inaccurate detector panel")
    bound = int(abs(w).sum(axis=1).max())
    worst = int(abs(w).sum(axis=1).argmax())
    # An extremal perturbation demonstrates the worst-case constant on the affected output.
    if w[worst] @ np.sign(w[worst]) != bound:
        raise ValueError("Failed worst-case control")
    return dict(
        tap_indices=taps,
        worst_seam_index=worst,
        max_error_per_increment_error=bound,
        max_error_per_raw_reading_error=2 * bound,
        checked_increments=delta.size,
        maximum_first_change_sample=max(
            int(np.flatnonzero(v)[0]) + 1 for v in delta.T if v.any()
        ),
    )
