"""Predict the first release of each retained opening hand from delivered reports.

Only appointment lists, transactions and opening differences drive the decoder.
In particular, no active or final-delivery hand sign is an input.
"""

import numpy as np

from ..chime import ports, sphere
from ..unison_loom import connection, reader as field
from ..unison_shuttle.current.read import layers
from ..unison_shuttle.cycles.paths import arrangements
from ..unison_spindle.law import STEP


def _probabilities(h, j, retained):
    """Two propagated columns, plus one loss of relative block phase."""
    a, b = h[j, 0], h[j, 3]
    nominal, reset = abs(a + (-1j if j % 2 else 1) * b) ** 2 / 2
    if not retained:
        if abs(reset - nominal) > 1e-10:
            raise ValueError("no earlier reset possible")
        reset = dephase = nominal
    else:
        # The intervening operations preserve the 3+2 split, so the
        # cross term can be deleted at the detector instead of at reset.
        dephase = (abs(a[0]) ** 2 + abs(b[0]) ** 2) / 2
    return float(nominal), float(reset), float(dephase)


def forecasts(info, tape):
    """Opening nonunits whose retained hand fires at an active close, by (t,j)."""
    return _replay(info, tape, None)


def native(info, tape):
    """Post-check only. Share the native link arithmetic with the audit reader."""
    return _replay(info, tape, connection.Mesh(info))


def _replay(info, tape, calibration):
    mesh, left, right, u, v, x = arrangements(info, tape["lab"])
    if calibration is not None and not np.array_equal(mesh.pair, calibration.ends):
        raise ValueError("different edge addresses")
    T = info["passes"]
    slots = sphere._codes(info).reshape(mesh.n, T, 3).transpose(1, 0, 2)
    initial = np.asarray(info["initial_loads"], dtype=int) - 1
    if np.any(abs(initial) > 1):
        raise ValueError("bad opening load")
    contrast = tape["lo"] - tape["hi"]
    if (
        contrast.shape != u.shape
        or not np.isfinite(contrast).all()
        or (contrast == 0).any()
    ):
        raise ValueError("missing or tied opening")
    if not np.array_equal(x, (u + v) // 2 + ((u + v) % 2) * (contrast > 0)):
        raise ValueError("offer order disagrees with recorded split")

    # Tags permute with the hands. On cancellation the tags remain on
    # the two now-neutral hands until the end of that *whole* write.
    tag = np.arange(mesh.n)
    charge = initial.copy()
    ambiguous = np.zeros(mesh.n, dtype=bool)
    moves = np.zeros(mesh.n, dtype=int)
    hands = np.tile(field.RESET[None, :, None], (mesh.n, 1, 2))
    rows = []
    for t in range(T):
        turns = field.pulses(ports.H[mesh.port], np.sqrt(field.S) * contrast[t] / 2)
        if t == 0:
            if calibration is None:
                link = turns.copy()
            else:
                # Only the shared link recurrence is changed in this control.
                c = np.expm1(1j * (np.sqrt(field.S) * contrast[t] / 2))[:, None, None]
                link = (
                    np.eye(5) + c * ports.P[mesh.port] + c.conj() * ports.Q[mesh.port]
                )
            electric = np.zeros_like(link)
        gain = x[t] - u[t]
        odd = (u[t] + v[t]) % 2 == 1
        transported = np.zeros(mesh.n, dtype=bool)
        cancelled = np.zeros(mesh.n, dtype=bool)
        hands = STEP @ hands
        for edges in layers(mesh, left[t], right[t]):
            i, j = mesh.pair[edges].T
            a, b = tag[i], tag[j]
            q_left, q_right = charge[a], charge[b]
            if (q_left + 1 != u[t, edges]).any() or (q_right + 1 != v[t, edges]).any():
                raise ValueError("lost incoming charge")
            same = q_left * q_right == 1
            opposite = q_left * q_right == -1
            ambiguous[a[same]] = ambiguous[b[same]] = True
            victims = np.r_[a[opposite], b[opposite]]
            cancelled[victims] = True
            charge[victims] = 0
            hands[i] = turns[edges] @ hands[i]
            hands[j] = field.adjoint(turns[edges]) @ hands[j]
            swap = edges[odd[edges] & (gain[edges] != 0)]
            if swap.size:
                low, high = mesh.pair[swap].T
                src, dst = tag[low], tag[high]
                carriers = np.where(charge[src] != 0, src, dst)
                transported[carriers] = True
                tag[low], tag[high] = dst, src
                hands[low], hands[high] = (
                    field.adjoint(link[swap]) @ hands[high],
                    link[swap] @ hands[low],
                )
            if (charge[tag[i]] + 1 != x[t, edges]).any() or (
                charge[tag[j]] + 1 != v[t, edges] - gain[edges]
            ).any():
                raise ValueError("wrong destination")

        end = charge[tag]
        words = slots[t]
        if not np.array_equal(end + 1, words[:, -1] // 3 % 3):
            raise ValueError("wrong closing load")
        changed = (words // 27 != words // 3 % 3).any(axis=1)
        fire = changed & (end == 0)
        # Every cancellation yields two distinct first releases. Some
        # other triggers are neutral returns, outside this cohort.
        if not fire[cancelled[tag]].all() or not np.array_equal(
            changed[end != 0], transported[tag[end != 0]]
        ):
            raise ValueError("retention mask disagrees with the path")
        for block in (hands[:, :3], hands[:, 3:]):
            if not np.allclose(np.sum(abs(block) ** 2, axis=1), 0.5, atol=1e-8, rtol=0):
                raise ArithmeticError("lost hand normalization")
        for j in np.flatnonzero(cancelled[tag]).tolist():
            origin = int(tag[j])
            p, reset, dephase = _probabilities(hands, j, moves[origin] != 0)
            rows.append(
                dict(
                    origin=origin,
                    q=int(initial[origin]),
                    t=t + 1,
                    j=j,
                    moves=int(moves[origin]),
                    ambiguous=bool(ambiguous[origin]),
                    p=p,
                    reset=reset,
                    dephase=dephase,
                )
            )
        # Earlier moves count distinct active labels only, even when
        # several slots exchanged the same hand in that label.
        moves[transported & (charge != 0)] += 1
        hands[fire, :, 0] = field.RESET
        hands[changed, :, 1] = field.RESET
        if t + 1 < T:
            if calibration is not None:
                link, electric = calibration.step(link, electric, gain)
                continue
            _, gradient = field.loops_and_gradient(mesh, link)
            electric += gain[:, None, None] * field.Y - field.H * gradient
            link = link @ field.drift(electric)
    if not np.array_equal(charge[tag] + 1, info["final_loads"]):
        raise ValueError("unaccounted charges")
    released = {row["origin"] for row in rows}
    if len(rows) != len(released) or released != set(
        np.flatnonzero((initial != 0) & (charge == 0))
    ):
        raise ValueError("incomplete release history")
    return rows
