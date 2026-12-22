"""Recover radial releases and return periods using only signed total currents."""

import numpy as np
from ..unison_tally.meters import require
from ..unison_opposed.wave import E


def radial(start, kick, near, rev):
    """No clock coefficient, episode length, phase, gain, power or activity label."""
    steps, m, _ = kick.shape
    occupied = start != 0
    require(not occupied.all(), "need a vacancy")
    require(np.max(abs(kick + kick[:, near, rev])) <= 2 * E, "signed flow")
    change = np.where(abs(kick) > 5.0 / 6, np.sign(kick), 0.0).astype(int)
    require(
        np.all((abs(kick) <= 2.0 / 3 + E) | (abs(abs(kick) - 1) <= E)),
        "ambiguous transfer",
    )
    require(np.all(abs(change).sum(2) <= 1), "conflicting moves")
    count = occupied + np.cumsum(change.sum(2), axis=0)
    require(np.all((count == 0) | (count == 1)), "occupancy")
    gradient = np.cumsum(change - kick, axis=0)
    # Integrate the measured edge differences once on a tree. Two
    # constants per frame would require two disconnected components.
    depth = np.full(m, -1)
    depth[0] = 0
    route = [0]
    raw = np.zeros((steps, m))
    for h in route:
        for port, j in enumerate(near[h]):
            if depth[j] < 0:
                depth[j] = depth[h] + 1
                raw[:, j] = raw[:, h] - gradient[:, h, port]
                route.append(j)
    require(len(route) == m, "connected")
    empty = (count == 0).argmax(1)
    radius = (1 + np.arange(steps))[:, None] * E
    err = radius * (depth[None, :] + depth[empty, None]) + 1.0e-10
    r = raw - raw[np.arange(steps), empty, None]
    # Check every unused edge too. No phase gate or period was needed.
    miss = abs(r[:, :, None] - r[:, near] - gradient)
    require(
        np.all(miss <= err[:, :, None] + err[:, near] + radius[:, :, None]),
        "other paths",
    )
    require(np.all((count != 0) | (abs(r) <= err)), "vacant baseline")
    # Keep the resolution and require an actual separation.
    require(np.max(err) < 1.0 / 8, "unresolved precision")
    idle = abs(r) <= err
    open_spoke = r - err > 1.0 / 8
    require(np.all(idle | open_spoke), "unresolved release")
    require(np.all(r <= 1.0 / 3 + err), "unphysical allocation")
    active = np.vstack([np.zeros(m, bool), open_spoke])
    finish = active[:-1] & (~active[1:])
    require(not np.any(active[:-1] & (change.sum(2) != 0)), "moved during return")
    # Count completed waits from the observed transitions. Discard
    # only unfinished end fragments, retaining their count in the report.
    waiting = np.zeros(m, int)
    periods = []
    for opened, done in zip(open_spoke, finish, strict=True):
        periods.extend((1 + waiting[done]).tolist())
        waiting = np.where(opened, waiting + 1, 0)
    result = dict(
        returns=len(periods),
        unfinished=int(open_spoke[-1].sum()),
        lengths=sorted(set(periods)),
        radius=float(err.max()),
        moved=int((change == 1).sum()),
    )
    if np.any(open_spoke):
        low = float(np.max((r - err)[open_spoke]))
        high = float(np.min((r + err)[open_spoke]))
        result["intersection"] = [low, high]
    return result, active, change, gradient


def budget(change, gradient, gain, final, near):
    # F = measured electric + radial gradient. The transfer should
    # be the only wave kick left between successive corrected readings.
    last = np.concatenate([np.zeros_like(gradient[:1]), gradient[:-1]])
    raw = gain * 1.0e-6
    pre = raw + last
    post = final + gradient
    error = (1 + np.arange(len(gain)))[:, None, None] * E
    require(
        np.all(abs(post - pre - change) <= 2 * error + E + 1.0e-10), "stripped kick"
    )
    require(
        np.all(
            abs(last[change != 0])
            <= np.broadcast_to(error, last.shape)[change != 0] + 1.0e-10
        ),
        "active shift",
    )
    # Use one orientation per edge. A pulse adds a spatial difference,
    # whose square alone is not the energy of the matter.
    i, k = np.where(np.arange(len(near))[:, None] < near)
    v = gradient[:, i, k]
    nominal = (v**2).sum(1) / 2.0
    margin = (error[:, 0] * (abs(v) + error[:, 0] / 2)).sum(1)
    return dict(
        peak=float(max(nominal)),
        peak_error=float(max(margin)),
        minimum=float(min(nominal)),
        positive=int((nominal > margin).sum()),
    )
