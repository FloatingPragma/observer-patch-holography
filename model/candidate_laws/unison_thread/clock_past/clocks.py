"""Two conditional sign forecasts. Sign values never enter the forecasts."""

import numpy as np
from ...chime import ports
from ...unison_loom import reader, connection
from ...unison_shuttle.current.read import layers
from ...unison_spindle import law as spindle
from ...unison_weave.law import PLUS, TEST, setup
from ..law import trigger


def structure(mesh, w, lab, delta, gain):
    total = len(w)
    a, b = mesh.pair.T
    left = (lab[:, a] == b[None, :, None]).argmax(2)
    right = (lab[:, b] == a[None, :, None]).argmax(2)
    times = np.arange(total)[:, None]
    if not np.all(lab[times, a, left] == b) or not np.all(lab[times, b, right] == a):
        raise ValueError("missing pair")
    code = w[times, a, left].astype(int)
    u, v, x, y = code // 27, code // 9 % 3, code // 3 % 3, code % 3
    if not np.all(27 * v + 9 * u + 3 * y + x == w[times, b, right]):
        raise ValueError("different opposite word")
    if not np.all(x - u == gain) or not np.all(
        x == (u + v) // 2 + (u + v) % 2 * (delta > 0)
    ):
        raise ValueError("wrong split")
    chain = w.transpose(1, 0, 2).reshape(mesh.n, -1)
    if not np.all(chain[:, :-1] // 3 % 3 == chain[:, 1:] // 27):
        raise ValueError("broken timeline")
    return left, right, ((u + v) % 2 == 1) & (x != u)


def forward(info, w, lab, delta, gain):
    mesh = reader.layout(info)
    if not np.all(np.sort(lab, axis=2) == np.sort(info["neighbors"], axis=1)):
        raise ValueError("wrong neighbors")
    left, right, moved = structure(mesh, w, lab, delta, gain)
    n = mesh.n
    vectors = np.tile(reader.RESET[None, :, None], (n, 1, 2))
    # The comparison includes every release, starting afresh at the measured reset.
    starts = np.zeros(n, dtype=int)
    origin = np.arange(n)
    crossings = np.zeros(n, dtype=int)
    out = {}
    for t, ask in enumerate(trigger(w)):
        pulse = reader.pulses(ports.H[mesh.port], np.sqrt(1 / 3) * delta[t] / 2)
        if t == 0:
            link = pulse.copy()
            e = np.zeros_like(link)
        vectors[:, :, 0] = vectors[:, :, 0] @ spindle.STEP.T
        for idx in layers(mesh, left[t], right[t]):
            a, b = mesh.pair[idx].T
            vectors[a] = pulse[idx] @ vectors[a]
            vectors[b] = reader.adjoint(pulse[idx]) @ vectors[b]
            f = idx[moved[t, idx]]
            a, b = mesh.pair[f].T
            vectors[a], vectors[b] = (
                reader.adjoint(link[f]) @ vectors[b],
                link[f] @ vectors[a],
            )
            for x in (starts, origin, crossings):
                x[a], x[b] = x[b], x[a]
            crossings[a] += 1
            crossings[b] += 1
        for home in np.flatnonzero(ask):
            amp = vectors[home, 0] + (-1j if home % 2 else 1) * vectors[home, 3]
            out[(t + 1, int(home))] = (
                int(starts[home]),
                int(origin[home]),
                int(crossings[home]),
                *(abs(amp) ** 2 / 2),
            )
        starts[ask] = t + 1
        origin[ask] = np.flatnonzero(ask)
        crossings[ask] = 0
        vectors[ask] = reader.RESET[:, None]
        _, grad = reader.loops_and_gradient(mesh, link)
        e += gain[t, :, None, None] * reader.Y - grad / 3
        link = link @ reader.drift(e)
    return out


def backwards(info, w, lab, delta):
    # Build each write's transfer matrices by walking the appointments
    # of the exiting detector in reverse. Never reuse the forward tag map.
    mesh = connection.Mesh(info)
    edge = {tuple(pair): k for k, pair in enumerate(mesh.ends)}
    p = setup(info)[-1]
    w = w.astype(int)
    old, new = w // 27, w // 3 % 3
    ask = ((old != new).any(-1)) & (new[:, :, -1] == 1)
    moved = (old != new) & (abs(old - w // 9 % 3) == 1)
    slots = np.empty_like(lab, dtype=int)
    idx = np.empty_like(lab, dtype=int)
    n = len(info["faces"])
    for h, row in enumerate(info["neighbors"]):
        for j in row:
            t, k = np.nonzero(lab[:, h] == j)
            slots[t, h, k] = (lab[t, j] == h).argmax(1)
            idx[t, h, k] = edge[min(h, j), max(h, j)]
    adj = connection.adj
    op = []
    # The triplet generator is a projector. Use its polynomial exponential.
    g = spindle.G[:3, :3]
    step = np.eye(5, dtype=complex)
    step[:3, :3] += np.expm1(1j * np.pi / 6) * g
    step[3:, 3:] *= np.exp(1j * np.pi * (3 + np.sqrt(5)) / 12)
    for t in range(len(w)):
        z = np.expm1(1j * delta[t] / np.sqrt(12))[:, None, None]
        pulse = np.eye(5) + z * ports.P[p] + z.conj() * ports.Q[p]
        if t == 0:
            link = pulse.copy()
            e = np.zeros_like(link)
        gain = np.zeros(len(p), int)
        for home in range(n):
            for k, j in enumerate(lab[t, home]):
                if j < home:
                    gain[idx[t, home, k]] = old[t, home, k] - new[t, home, k]
        op.append((link, pulse))
        link, e = mesh.step(link, e, gain)
    out = {}
    for t, j in zip(*np.nonzero(ask), strict=True):
        v = np.column_stack([TEST[j % 2]] * 2)
        h = int(j)
        count = 0
        for r in range(t, -1, -1):
            link, pulse = op[r]
            k = 2
            while k >= 0:
                a = idx[r, h, k]
                b = lab[r, h, k]
                if moved[r, h, k]:
                    v = (link[a] if h < b else adj(link[a])) @ v
                    count += 1
                    h, k = b, slots[r, h, k]
                v = (adj(pulse[a]) if mesh.ends[a, 0] == h else pulse[a]) @ v
                k -= 1
            v[:, 0] = step @ v[:, 0]
            if r == 0 or ask[r - 1, h]:
                break
        out[(int(t + 1), int(j))] = (int(r), int(h), count, *abs(PLUS.conj() @ v) ** 2)
    return out
