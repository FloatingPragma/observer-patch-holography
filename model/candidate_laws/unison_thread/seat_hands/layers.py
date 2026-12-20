"""Propagate all conditional forecasts from the measured endpoint words."""

import numpy as np

from ...chime import ports, sphere
from ...unison_loom import reader as f
from ...unison_shuttle.current.read import layers
from ...unison_shuttle.cycles.paths import arrangements
from ...unison_spindle.law import BASIS, FREQUENCIES, STEP
from ..seat_wave.launch import releases


def forecast(head, tape):
    if "seed" in head or set(tape) != {"lo", "hi", "lab"}:
        raise ValueError("unexpected inputs")
    mesh, left, right, u, v, x = arrangements(head, tape["lab"])
    n, times = mesh.n, head["passes"]
    words = sphere._codes(head).reshape(n, times, 3)
    eligible = np.zeros((times, n), bool)
    for k, home, _ in releases(head, times):
        eligible[k, home] = True
    contrast = tape["lo"] - tape["hi"]
    if (contrast == 0).any() or not np.array_equal(
        x, (u + v) // 2 + ((u + v) % 2) * (contrast > 0)
    ):
        raise ValueError("offer direction")
    origins = np.arange(n)
    alternate = origins.copy()
    q = np.array(head["initial_loads"], dtype=int) - 1
    released = np.zeros(n, bool)
    moves = np.zeros(n, int)
    like = np.zeros(n, int)
    opportunities = np.zeros(n, int)
    axis = ports.H[mesh.port]
    half = (BASIS * np.exp(-1j * np.pi / 12 * FREQUENCIES)) @ BASIS.conj().T
    after = np.eye(5, dtype=complex)
    after[3:, 3:] = half[3:, 3:]
    before = after.copy()
    before[:3, :3] = STEP[:3, :3]
    # Ordinary and exchanged, plus stationary / moving candidate columns
    # for the two placement controls. At close keep only one of each pair.
    hands = np.tile(f.RESET[None, :, None], (n, 1, 4))
    outputs = {}
    for k in range(times):
        turns = f.pulses(axis, contrast[k] / np.sqrt(12))
        if k == 0:
            link = turns.copy()
            e = np.zeros_like(link)
        gain = x[k] - u[k]
        cols = np.concatenate(
            [STEP @ hands, half @ hands[:, :, 2:3], before @ hands[:, :, 3:4]], axis=2
        )
        for group in layers(mesh, left[k], right[k]):
            i, j = mesh.pair[group].T
            a, b = u[k, group], v[k, group]
            same = (a == b) & (a != 1)
            like[origins[i[same]]] += 1
            like[origins[j[same]]] += 1
            cols[i] = turns[group] @ cols[i]
            cols[j] = f.adjoint(turns[group]) @ cols[j]
            swap = ((a + b) % 2 == 1) & (gain[group] != 0)
            src, dst = i[swap], j[swap]
            gate = link[group[swap]]
            cols[src], cols[dst] = f.adjoint(gate) @ cols[dst], gate @ cols[src]
            origins[src], origins[dst] = origins[dst], origins[src]
            alternate[src], alternate[dst] = alternate[dst], alternate[src]
            if same.any():
                src, dst = i[same], j[same]
                gate = link[group[same]]
                cols[src, :, 1:2], cols[dst, :, 1:2] = (
                    f.adjoint(gate) @ cols[dst, :, 1:2],
                    gate @ cols[src, :, 1:2],
                )
                alternate[src], alternate[dst] = alternate[dst], alternate[src]
        end = words[:, k, -1] // 3 % 3
        changed = (words[:, k] // 27 != words[:, k] // 3 % 3).any(axis=1)
        seen = (q[origins] != 0) & ~released[origins] & (end == 1)
        if not changed[seen].all():
            raise ValueError("release missing its detector")
        for j in np.flatnonzero(seen).tolist():
            tag = int(origins[j])
            if q[alternate[j]] != q[tag]:
                raise ValueError("route changed sign")
            z = cols[j, 0, :4] + (1 if j % 2 == 0 else -1j) * cols[j, 3, :4]
            outputs[k + 1, j] = dict(
                origin=tag,
                other=int(alternate[j]),
                q=int(q[tag]),
                moves=int(moves[tag]),
                like=int(like[tag]),
                opportunities=int(opportunities[tag]),
                p=(abs(z) ** 2 / 2).tolist(),
            )
        released[origins[seen]] = True
        travelling = changed & (end != 1)
        moves[origins[travelling]] += 1
        opportunities[origins[eligible[k]]] += 1
        hands = cols[:, :, :4].copy()
        hands[travelling, :, 2:3] = half @ cols[travelling, :, 4:5]
        hands[travelling, :, 3:4] = after @ cols[travelling, :, 5:6]
        hands[changed & (end == 1)] = f.RESET[:, None]
        if k + 1 < times:
            _, gradient = f.loops_and_gradient(mesh, link)
            e = e + gain[:, None, None] * f.Y - f.H * gradient
            link = link @ f.drift(e)
    if len(outputs) != 2 * head["strict_repairs"]:
        raise ValueError("incomplete release census")
    return outputs
