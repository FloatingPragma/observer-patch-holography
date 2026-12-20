"""Exclude fixed five-slot profiles, allowing independent local phases."""

import numpy as np
from .forecast import WIDTH, FINE, Z, require


def rigidity(lab, near):
    # The reader must have checked the joint clock comparison before this test.
    # From each four successive displays take the three transports connecting them.
    n = len(near)
    stamp = lab[:, :, -WIDTH]
    where = stamp.argsort(axis=0)[1:]
    values = lab[where, np.arange(n), -20:] / FINE
    z = values[:, :, 7:10] + 1j * values[:, :, 17:20]
    i, k = np.where(np.arange(n)[:, None] < near)
    row = z[:-1, i, k]
    require(len(row) >= 3 and np.max(np.abs(abs(row) - 1)) <= Z, "phases")
    step = row[1:] * row[:-1].conj()
    direct = abs(step[1:] - step[:-1])
    # On a unit circle this is the same defect, with a different measurement
    # error from the repeated middle reading.
    cross = abs(row[2:] * row[:-2] - row[1:-1] ** 2)
    tol = 2 * (2 * Z + Z**2) + 1e-10
    require(np.max(abs(direct - cross)) <= 2 * tol, "transport identity")
    margin = np.minimum(direct, cross) - tol
    # A nonzero mean requires an active edge on EACH port. A single
    # forbidden edge at a home therefore suffices to exclude that home.
    incident = np.empty((n, 3), dtype=int)
    for edge, (h, slot) in enumerate(zip(i, k, strict=True)):
        peer = near[h, slot]
        incident[h, slot] = edge
        incident[peer, list(near[peer]).index(h)] = edge
    strongest = margin[:, incident].max(axis=2)
    return dict(
        blocks=len(margin),
        edges=len(i),
        all_edges=int((margin.min(1) > 0).sum()),
        excluded=int((strongest.min(1) > 0).sum()),
        home_margin=float(strongest.min()),
        least=float(margin.min()),
        full_floor=float(margin.max(0).min()),
        untested=int(np.count_nonzero(margin <= 0)),
    )
