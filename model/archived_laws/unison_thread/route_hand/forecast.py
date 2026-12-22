"""Link-product and phase controls, with every local pulse retained."""

import numpy as np
from ...chime import ports, sphere
from ...unison_loom import connection as field
from ...unison_weave.law import PLUS, TEST, setup
from ..passage.audit import _paths, _tick
from ..turnaround import forecast

NAMES = ("native", "closed", "no_turn", "mixed")
SPLIT_NAMES = ("native", "gain_only", "no_turn", "force_only")
PAD = 1e-7


def interval(row):
    a, b = row["cut"]
    return row["moves"][a][0], row["moves"][b][0]


def spin(row, seq):
    """Detector to preparation, using matrices reconstructed in forward order."""
    a, b = row["cut"]
    first, last = interval(row)
    x = [m for kind, m, _ in seq if kind == "cross"]
    alt = np.eye(5, dtype=complex)
    for op in x[a:b]:
        alt = alt @ op.conj().T
    analyzer = TEST[row["j"] % 2]
    vec = np.stack([analyzer] * 3)
    k = len(x)
    t = row["t"]
    for kind, m, _ in reversed(seq):
        next_vec = (m.conj().T @ vec.T).T
        if kind == "free":
            if first < t <= last:
                next_vec[2] = vec[2]
            t -= 1
        if kind == "cross":
            k -= 1
            if k == b:
                next_vec[1] = alt.conj().T @ vec[1]
        vec = next_vec
    if k or t:
        raise ValueError("incomplete propagation")
    x = vec.conj() * PLUS
    mixed = sum(abs(x[0, sl].sum()) ** 2 for sl in (slice(3), slice(3, 5)))
    result = np.r_[abs(x.sum(axis=1)) ** 2, mixed]
    if "gain_phase" in row:
        # Retrospective component split. The central action commutes
        # through every gate, so act on the projection amplitudes.
        u = np.exp(row["gain_phase"] * np.diag(field.Y) / 3)
        result[1] = abs((x[1] * u).sum()) ** 2
        result[3] = abs((x[0] * u.conj()).sum()) ** 2
    # Diagnostic for a stipulated analyser at the reunion only.
    v = PLUS.copy()
    for _, gate, _ in seq:
        v = gate @ v
    return result, v


def native(info, tape, rows):
    """Independent forward vectors with signed words from the opposite endpoints."""
    mesh = field.Mesh(info)
    axes = setup(info)[-1]
    words = sphere._codes(info).reshape(len(info["faces"]), -1, 3)
    sites = [r["origin"] for r in rows]
    v = np.tile(PLUS, (len(rows), 3, 1))
    partial = np.tile(np.eye(5, dtype=complex), (len(rows), 1, 1))
    crossings = np.zeros(len(rows), int)
    last = max(r["t"] for r in rows)
    out = [None] * len(rows)
    tick = _tick(1)
    for t in range(1, last + 1):
        paths, _, gain = _paths(
            mesh.ends, tape["lab"][t - 1], words[:, t - 1].astype(int)
        )
        angle = (
            np.sqrt(field.S)
            * (tape["lo"][t - 1] - tape["hi"][t - 1])[:, None, None]
            / 2
        )
        c = np.expm1(1j * angle)
        pulse = np.eye(5) + c * ports.P[axes] + c.conj() * ports.Q[axes]
        if t == 1:
            link = pulse.copy()
            electric = np.zeros_like(link)
        for k, row in enumerate(rows):
            if out[k] is not None:
                continue
            a, b = row["cut"]
            start, stop = interval(row)
            op, sites[k], live = paths[sites[k]]
            spun = (tick @ v[k].T).T
            if start < t <= stop:
                spun[2] = v[k, 2]
            for e, i, j, single, swap in op:
                pulse_op = pulse[e] if i < j else pulse[e].conj().T
                spun = (pulse_op @ spun.T).T
                if swap:
                    move = int(crossings[k])
                    if move <= b and (not single or row["moves"][move] != [t, e, i, j]):
                        raise ValueError("different movement")
                    cross = link[e] if i < j else link[e].conj().T
                    nxt = (cross @ spun.T).T
                    if a <= move < b:
                        partial[k] = cross @ partial[k]
                    elif move == b:
                        nxt[1] = partial[k].conj().T @ spun[1]
                    crossings[k] += 1
                    spun = nxt
            v[k] = spun
            if t == row["t"]:
                if (
                    sites[k] != row["j"]
                    or crossings[k] <= b
                    or live != row.get("focus", False)
                ):
                    raise ValueError("different endpoint")
                detector = TEST[sites[k] % 2]
                full = abs(spun @ detector.conj()) ** 2
                mixed = 0.5 * (abs(spun[0, 0]) ** 2 + abs(spun[0, 3]) ** 2)
                if "phase_check" in row:
                    # Equivalent relative triplet phase in the detector
                    # frame, with the common phase stripped off.
                    z = np.exp(5j * row["phase_check"] / 18)
                    g = np.array([z, z, z, 1.0, 1.0])
                    full[1] = abs((spun[1] * g) @ detector.conj()) ** 2
                    mixed = abs((spun[0] * g.conj()) @ detector.conj()) ** 2
                out[k] = (np.r_[full, mixed], spun[0])
        if t < last:
            link, electric = mesh.step(link, electric, gain)
    return out


def calculate(info, tape, rows):
    if not rows:
        return []
    sequences = forecast.transforms(info, tape, rows)
    forward = native(info, tape, rows)
    out = []
    for row, seq, (p, v) in zip(rows, sequences, forward, strict=True):
        q, w = spin(row, seq)
        diff = float(max(abs(p - q)))
        if not np.isfinite(p + q).all() or min(p) < 0 or max(p) > 1:
            raise ValueError("invalid probabilities")
        names = SPLIT_NAMES if "gain_phase" in row else NAMES
        out.append((dict(zip(names, map(float, p), strict=True)), diff, v, w))
    return out
