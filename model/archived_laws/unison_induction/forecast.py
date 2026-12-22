"""Forecast from earlier comparisons and the two final opening offers.

Do not pass final charge words, final close, hands, seal hashes, randomness,
preparation ids or hidden link registers to this calculation.
"""

import numpy as np
from ..unison_loom import connection
from ..unison_weave.law import setup
from ..chime import ports


def local_charge(issued, slot, lo1, hi1, close0, homes):
    # issued[i] is the recorded change in load on the first report.
    # Sign at the smaller home is positive. Read the outward cut.
    return float(
        sum(s * (close0[e] + (lo1[e] + hi1[e]) / 2) / 2 for i in homes for e, s in slot[i])
        - sum(issued[i] for i in homes)
    )


def predict(graph, prior, visits, lo, hi, close, q):
    """Predict from packet prefixes for the prepared two-meeting layouts only."""
    # This forecast applies specifically to the two consecutive meetings
    # at homes 0 and 6. The launch is 0. Only recorded outgoing histories
    # up to, but excluding, the second comparison are accepted.
    T = len(prior)
    if not (len(visits) == len(close) == T and len(lo) == len(hi) == T + 1 and T in (2, 3)):
        raise ValueError("wrong prefix")
    if set(graph) != {"neighbors", "faces", "level", "partners", "ballots"}:
        raise ValueError("unexpected forecast inputs")
    if graph["partners"][0][0] != 6 or graph["partners"][6][0] != 0:
        raise ValueError("wrong split")
    mesh = connection.Mesh(graph)
    ends = mesh.ends
    n = len(graph["faces"])
    slot = [[] for _ in range(n)]
    edge = {}
    for e, (i, j) in enumerate(ends):
        slot[i].append((e, 1))
        slot[j].append((e, -1))
        edge[i, j] = e, 1
        edge[j, i] = e, -1
    split = edge[0, 6][0]
    z = (lo - hi) / np.sqrt(12.0)
    port = setup(graph)[-1]
    # The classical part is a deterministic calculation from received
    # settings. The launch apertures do not alter the offer mean.
    u = np.stack([ports.pulse(i, x) for i, x in zip(port, z[0], strict=True)])
    E = np.zeros_like(u)
    angles = z[0].copy()
    phase = 0.0
    rotor = 0.0
    info = 0
    logodds = 0.0
    h = [0, 0]
    swaps = [0, 0]
    path = [[0], [6]]
    flux = np.zeros((2, len(ends)), int)
    flux[1, split] = -q
    for t in range(T):
        for arm in (0, 1):
            i = path[arm][-1]
            a = 1 if t == 0 else 0
            while a < 3:
                word = int(prior[t, i, a])
                j = int(visits[t, i, a])
                e, orient = edge[i, j]
                if word // 27 != 2 or word // 9 % 3 != 1:
                    raise ValueError("unplanned encounter")
                phase += (-1) ** arm * orient * z[t, e]
                if word // 3 % 3 == 1:
                    phase += (-1) ** arm * orient * angles[e]
                    flux[arm, e] -= q * orient
                    swaps[arm] += 1
                    path[arm].append(j)
                    a = visits[t, j].tolist().index(i)
                    i = j
                else:
                    h[arm] += 1
                a += 1
        if np.max(abs(flux)) > 1:
            raise ValueError("flux boundary")
        if t == 0:
            dest = [x[-1] for x in path]
        # All lower gains are already in the completed prefixes.
        words = np.array([prior[t, i, visits[t, i].tolist().index(j)] for i, j in ends], int)
        gain = words // 3 % 3 - words // 27
        u, E = mesh.step(u, E, gain)
        center = connection.central(E)
        angles += center / 3
        # The previous close and next opening mean have equal variance.
        # Neither the difference of the openings nor their sign enters L.
        y = (close[t] + (lo[t + 1] + hi[t + 1]) / 2) / 2 - center
        delta = flux[0] - flux[1]
        info += int(delta @ delta)
        logodds += float((2 * y - flux[0] - flux[1]) @ delta) / 3
        rotor += float((flux[0] + flux[1]) @ delta) / 6
    if path[0][-1] != 0 or path[1] != [6] or 0 in dest or len(set(dest)) != 2:
        raise ValueError("wrong return")
    phase += angles[split] - z[0, split] + 2 * z[T, split]
    # A conditional phase is observable only if the two histories have
    # identical link occupation after the final transfer to the meter.
    flux[0, split] -= q
    same = bool(np.all(flux[0] == flux[1]))
    V = 1.0 / np.cosh(logodds / 2)
    issued = prior[0, :, -1] // 3 % 3 - prior[0, :, 0] // 27
    charges = [local_charge(issued, slot, lo[1], hi[1], close[0], v) for v in [[0], dest]]
    return dict(
        d=h[0] - h[1],
        moves=swaps[0] - swaps[1],
        path=path[0],
        same=same,
        turns=float(phase),
        rotor=rotor,
        contrast=float(V),
        info=info,
        source=-charges[0],
        destination=charges[1],
    )


def natural(q):
    """Phase lag of one hold in radians on a chosen lift of the circle."""
    return {-1: (3 + np.sqrt(5)) * np.pi / 6, 1: np.pi / 3, 0: (5 + np.sqrt(5)) * np.pi / 6}[q]


def prob(x, q, omega=None, *, erase=False, ignore=False, blind=False, forget=False, no_rotor=False):
    if erase or (not x["same"] and not forget):
        return 0.5
    if omega is None:
        omega = natural(q)
    v = 1 if ignore else np.exp(-x["info"] / 12) if blind else x["contrast"]
    angle = q * x["turns"] + (0 if no_rotor else x["rotor"]) - x["d"] * omega
    return 0.5 + 0.5 * v * np.cos(angle)
