"""Calculate the three-by-three response on a closed face using fixed-number sectors."""

import numpy as np
from scipy.spatial.transform import Rotation


def responses(panel, bookings):
    """Return one matrix for each (origin, receiver, exposure).

    Rotate to the eigenbasis of the two-level conversion. Compute the longitudinal
    and transverse entries independently. In particular the calculation never
    equates the two amplitudes or assumes a clock composition law.
    """
    if panel.same_sign or np.ptp(panel.costs) != 0:
        raise ValueError("This basis needs opposite hops and uniform home costs")
    addresses = panel.layout.homes
    sites = [(addresses.index(x), addresses.index(y), t) for x, y, t in bookings]
    times = {t for _, _, t in sites}
    if not sites:
        return []
    axis = np.arctan2(panel.conversion, panel.costs[0])
    frame = Rotation.from_rotvec([0.0, axis, 0.0]).as_matrix()
    gap = np.hypot(panel.conversion, panel.costs[0])
    counts = panel.z.sum(axis=1)
    longitudinal = np.zeros(len(sites))
    transverse = np.zeros(len(sites), complex)
    previous = None
    older = {}
    for number in np.unique(counts):
        here = np.flatnonzero(counts == number)
        block = panel.transport[here][:, here]
        energies, vectors = np.linalg.eigh(block.toarray())
        if previous is not None:
            # For each port, identify the two occupation lists joined by
            # local pair creation. All nonzero entries of that map are one.
            moves = [add[here][:, previous].nonzero() for add in panel.creation]
        for t in times:
            phases = np.exp(-1j * t * (energies + gap * number))
            u = (vectors * phases) @ vectors.T
            z = panel.z[here]
            values = z.T @ (abs(u) ** 2) @ z
            for i, (x, y, stop) in enumerate(sites):
                if stop != t:
                    continue
                longitudinal[i] += values[y, x]
                if previous is not None:
                    to_x, from_x = moves[x]
                    to_y, from_y = moves[y]
                    transverse[i] += np.vdot(
                        older[t][np.ix_(from_y, from_x)], u[np.ix_(to_y, to_x)]
                    )
            older[t] = u
        previous = here

    result = []
    for z, k in zip(longitudinal, 2 * transverse, strict=True):
        matrix = np.array([[k.real, k.imag, 0], [-k.imag, k.real, 0], [0, 0, z]])
        result.append((frame @ matrix @ frame.T) / panel.size)
    return result
