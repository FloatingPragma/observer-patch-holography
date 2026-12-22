"""Local instruments at 15. Use the decoded chart, words and reported meters."""

import json
from math import sqrt

import numpy as np
from scipy.special import ndtr

from .. import front, packet, readout
from . import run


def local(arm):
    """Only the observer's own ordered contacts, closing meters and three loops."""
    info, t, h = arm
    data = readout.project(arm, 15, min(5, len(h)))
    if data["corners"] != [4, 9, 5]:
        raise ValueError("unexpected corners")
    # project orders its meter columns by the insertion order of the edge lookup.
    from .. import forecast

    address = {e: pair for pair, e in forecast.edges(info).items() if 15 in pair}
    if address != {18: (6, 15), 19: (10, 15), 21: (5, 15)}:
        raise ValueError("unexpected edges")
    rates = np.array(data["rate"])
    trace = rates[3, [0, 2, 1]]
    p = (2 * trace[:, 1] - 3 * trace[:, 3]) * 2 / 25
    k = []
    for edge in [19, 21, 18]:
        peer = address[edge][0]
        slot = data["orders"][3].index(peer)
        # All three peers have lower addresses. Gain of the peer is minus own.
        change = data["own_after"][3][slot] - data["own_before"][3][slot]
        meter = np.array(data["meters"]["close"])[:, list(address).index(edge)]
        k.append(meter[3] - meter[2] + change)
    return p, np.array(k), rates[4, 1] if len(h) >= 5 else None


def pulses(arm):
    """Check the transfer and the separate ring current from both ends' reports."""
    info, t, h = arm
    mesh = front.field.layout(info)
    gains = front._gains(mesh, front._words(info)[:4], t["lab"][:4])
    ring = next(
        (row, signs)
        for v, ids, b in mesh.rings
        for c, row, signs in zip(v, ids, 1 - 2 * b)
        if c == 9
    )
    return gains[2], int(gains[3, ring[0]] @ ring[1])


def complex_pair(x):
    return x[::2] + 1j * x[1::2]


def as_real(x):
    return np.column_stack([x.real, x.imag]).ravel().tolist()


def panel(data, name, z):
    keys = [name + xy + z for xy in ("00", "10", "01", "11")]
    entries = [data[k] for k in keys]
    values = [local(arm) for arm in entries]
    before = pulses(entries[0])[0]
    columns = {}
    for key, arm, (p, k, _) in zip(keys, entries, values):
        gains, curl = pulses(arm)
        delta = gains - before
        dp = p - values[0][0]
        dk = k - values[0][1]
        predicted = np.array([dp[0] + dp[2], -dp[1] - dp[2], -dp[0] + dp[1]])
        columns[key] = dict(
            changed={str(j): int(delta[j]) for j in np.flatnonzero(delta)},
            curl=curl,
            P=dp.tolist(),
            K=dk.tolist(),
            residual=float(max(abs(dk - predicted))),
            writes=len(arm[2]),
        )
    mat = np.array([columns[key]["K"][:2] for key in keys[1:3]]).T
    out = dict(
        columns=columns,
        determinant=float(np.linalg.det(mat)),
        singular=np.linalg.svd(mat, compute_uv=False).tolist(),
        missing=[key for key, (_, _, last) in zip(keys, values) if last is None],
    )
    if not out["missing"]:
        base, x, y, xy = [complex_pair(v[2]) for v in values]
        a = x - base
        b = xy - y
        d = b - a
        corrected = np.exp(1j * np.array([1 / 9, -1 / 6])) * b - a
        # Four independent reads with per-coordinate variance 3.
        distance = float(np.linalg.norm(d) / sqrt(12))
        out.update(
            A=as_real(a),
            B=as_real(b),
            mixed=as_real(d),
            corrected=as_real(corrected),
            ratio=(abs(b) / abs(a)).tolist(),
            fresh_distance=distance,
            fresh_success=float(ndtr(distance / 2)),
        )
    return out


def report():
    data = run.load()
    return dict(
        receipt=packet.digest(run.BOOK),
        panels={
            name + z: panel(data, name, z)
            for name in sorted({k[0] for k in data})
            for z in "01"
        },
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
