"""Read all complete reset intervals in two central trajectory descriptions."""

import json

import numpy as np
from scipy.special import rel_entr

from ...chime import ports, sphere
from ...unison_loom import reader, connection
from ...unison_shuttle.current.read import layers
from ...unison_shuttle.cycles.paths import arrangements
from ...unison_spindle.law import BASIS, FREQUENCIES
from ...unison_weave.law import PLUS, TEST, setup
from .. import law
from ..clock_past import clocks
from ..passage.audit import _tick
from ..seat_radar import read as radar
from . import clock


def steps(values, axis):
    # Consecutive equal brackets along each carrier, excluding the axis
    # (a boundary event at the beginning or end of a run).
    k = np.arange(len(values))[:, None]
    keep = (values[1:] == values[:-1]) & ~axis[1:] & ~axis[:-1]
    start = np.maximum.accumulate(
        np.where(np.vstack([np.zeros_like(axis[:1]), keep]), 0, k), axis=0
    )
    end = np.minimum.accumulate(
        np.where(np.vstack([keep, np.zeros_like(axis[:1])]), len(k), k)[::-1], axis=0
    )[::-1]
    return (k - start + 1) / (end - start + 2)


def chart(bins, track):
    n = len(track)
    axis = track == 0
    t = np.arange(1, n + 1)[:, None]
    p, f = bins[t, track].transpose(2, 0, 1)
    ok = (p > 0) & (f < len(bins))
    U = np.where(axis, t, p + steps(p, axis))
    V = np.where(axis, t, f - 1 + steps(f, axis))
    if not ((p <= U) & (U < p + 1) & (f - 1 < V) & (V <= f) & (V >= U)).all():
        raise ValueError("different central comparison")
    r = (V - U) / 2
    dt = np.diff((V + U) / 2, axis=0)
    if (np.diff(U, axis=0) <= 0).any() or (np.diff(V, axis=0) <= 0).any():
        raise ValueError("noncausal leg")
    upper = np.diff(U, axis=0) * np.diff(V, axis=0)
    room = 4 * r[1:] * r[:-1]
    lower = np.maximum(0, upper - room)
    target = np.clip(1.0, lower, upper)
    half = np.divide(upper - target, room, out=np.zeros_like(room), where=room > 0)
    angle = np.cumsum(
        np.vstack(
            [
                np.zeros_like(t[:1] + track[:1]),
                2 * np.arcsin(np.sqrt(np.clip(half, 0, 1))),
            ]
        ),
        axis=0,
    )
    coords = r * np.exp(1j * angle)
    np.testing.assert_allclose(
        dt**2 - abs(np.diff(coords, axis=0)) ** 2, target, atol=1e-10, rtol=0
    )
    duration = np.ones((*track.shape, 3))
    duration[1:, :, 1] = np.sqrt(upper)
    duration[1:, :, 2] = np.sqrt(target)
    return ok, duration


def select(h, tape, key):
    full, lab, last = radar.packet(key)
    if last != len(tape["lab"]):
        raise ValueError("different clock stop")
    np.testing.assert_array_equal(lab[:last], tape["lab"])
    bins = radar.brackets(full, lab)
    mesh, left, right, a, b, x = arrangements(h, tape["lab"])
    words = sphere._codes(h).reshape(mesh.n, last, 3).transpose(1, 0, 2)
    delta = tape["lo"] - tape["hi"]
    gain = x - a
    _, _, swap = clocks.structure(mesh, words, tape["lab"], delta, gain)
    marker = np.arange(mesh.n)
    tags = []
    for t in range(last):
        for group in layers(mesh, left[t], right[t]):
            i, j = mesh.pair[group[swap[t, group]]].T
            marker[i], marker[j] = marker[j], marker[i]
        tags.append(marker.copy())
    home = np.argsort(tags, axis=1)
    ok, intervals = chart(bins, home)
    obs = np.arange(last)[:, None]
    ask = law.trigger(words)
    reads = ask[obs, home]
    mask = np.zeros_like(ask)
    output = {}
    for col in range(mesh.n):
        previous = None
        for k in np.flatnonzero(reads[:, col]):
            if previous is not None and ok[previous : k + 1, col].all():
                mask[previous + 1 : k + 1, col] = True
                output[(int(k), int(home[k, col]))] = (
                    int(previous),
                    int(home[previous, col]),
                )
            previous = k
    return words, delta, gain, tags, home, bins, intervals, mask, output


def plan(h, tape, key):
    words, delta, gain, tags, home, bins, intervals, mask, output = select(h, tape, key)
    last = len(words)
    obs = np.arange(last)[:, None]
    ask = law.trigger(words)
    reads = ask[obs, home]
    # Duration attached to the incoming hand at each free turn.
    local = intervals[obs, np.vstack([np.arange(home.shape[1]), tags[:-1]])]
    u = intervals[mask]
    stats = dict(
        total=int(ask.sum()),
        after_reset=int(ask.sum() - reads.any(0).sum()),
        kept=len(output),
        legs=len(u),
        slow=int((u[:, 1] < 1 - 1e-10).sum()),
        fast=int((u[:, 1] > 1 + 1e-10).sum()),
        forced_fast=int((u[:, 2] > 1 + 1e-10).sum()),
        range=[float(u[:, 1].min()), float(u[:, 1].max())],
    )
    return words, delta, gain, local, output, stats


def forward(h, lab, words, delta, gain, local):
    mesh = reader.layout(h)
    left, right, swap = clocks.structure(mesh, words, lab, delta, gain)
    vectors = np.tile(reader.RESET[None, :, None], (mesh.n, 1, 3))
    out = {}
    for k, ask in enumerate(law.trigger(words)):
        phase = np.exp(
            -1j * clock.W * FREQUENCIES[None, :, None] * local[k, :, None, :]
        )
        vectors = BASIS @ (phase * (BASIS.conj().T @ vectors))
        pulse = reader.pulses(ports.H[mesh.port], np.sqrt(1 / 3) * delta[k] / 2)
        if k == 0:
            link = pulse.copy()
            e = np.zeros_like(link)
        for group in layers(mesh, left[k], right[k]):
            a, b = mesh.pair[group].T
            vectors[a] = pulse[group] @ vectors[a]
            vectors[b] = reader.adjoint(pulse[group]) @ vectors[b]
            idx = group[swap[k, group]]
            a, b = mesh.pair[idx].T
            vectors[a], vectors[b] = (
                reader.adjoint(link[idx]) @ vectors[b],
                link[idx] @ vectors[a],
            )
        for j in np.flatnonzero(ask):
            amp = vectors[j, 0] + (-1j if j % 2 else 1) * vectors[j, 3]
            out[k, j] = abs(amp) ** 2 / 2
        vectors[ask] = reader.RESET[:, None]
        if k + 1 < len(lab):
            _, grad = reader.loops_and_gradient(mesh, link)
            e += gain[k, :, None, None] * reader.Y - grad / 3
            link = link @ reader.drift(e)
    return out


def reverse(h, lab, words, delta, local, output):
    # Build inverse slot and seam addresses directly, obtain the gain
    # from the higher home and walk back to a measured reset.
    mesh = connection.Mesh(h)
    left, right = mesh.ends.T
    masks = law.trigger(words)
    port = setup(h)[-1]
    u = words.astype(int)
    a, b, x = u // 27, u // 9 % 3, u // 3 % 3
    moved = (x != a) & (abs(a - b) == 1)
    slots = np.empty_like(lab, int)
    edges = np.empty_like(lab, int)
    ops = []
    for t, neighbors in enumerate(lab):
        i = (neighbors[left] == right[:, None]).argmax(1)
        j = (neighbors[right] == left[:, None]).argmax(1)
        slots[t, left, i] = j
        slots[t, right, j] = i
        edges[t, left, i] = edges[t, right, j] = np.arange(len(left))
        g = a[t, right, j] - x[t, right, j]
        z = np.expm1(1j * delta[t] / np.sqrt(12))[:, None, None]
        pulse = np.eye(5) + z * ports.P[port] + z.conj() * ports.Q[port]
        if t == 0:
            link = pulse.copy()
            e = np.zeros_like(link)
        ops.append((link, pulse))
        if t + 1 < len(lab):
            link, e = mesh.step(link, e, g)
    out = {}
    for (k, j), start in output.items():
        v = np.tile(TEST[j % 2][:, None], (1, 3))
        site = j
        for t in range(k, 0, -1):
            link, pulse = ops[t]
            pos = 2
            while pos >= 0:
                index = edges[t, site, pos]
                peer = lab[t, site, pos]
                if moved[t, site, pos]:
                    v = (
                        link[index] if site < peer else connection.adj(link[index])
                    ) @ v
                    site, pos = peer, slots[t, site, pos]
                v = (
                    connection.adj(pulse[index])
                    if site == left[index]
                    else pulse[index]
                ) @ v
                pos -= 1
            for col, duration in enumerate(local[t, site]):
                v[:, col] = _tick(duration).conj().T @ v[:, col]
            if masks[t - 1, site]:
                break
        if (t - 1, site) != start:
            raise ValueError("wrong reset")
        out[k, j] = abs(PLUS.conj() @ v) ** 2
    return out


def score(p, q, y):
    a, b = [np.where(y > 0, r, 1 - r) for r in (p, q)]
    if np.min(a) <= clock.PAD:
        raise ValueError("invalid numerator")
    return dict(
        plus_prediction=float(q.sum()),
        estimated_log_ratio=float((rel_entr(p, q) + rel_entr(1 - p, 1 - q)).sum()),
        observed_log_ratio=float(np.log((a - clock.PAD) / (b + clock.PAD)).sum()),
    )


def calculate(key):
    h, tape, y = clock.read(key)
    w, d, g, local, queries, stats = plan(h, tape, key)
    lab = tape["lab"]
    p = forward(h, lab, w, d, g, local)
    r = reverse(h, lab, w, d, local, queries)
    if set(p) != set(zip(*np.nonzero(y), strict=True)) or set(r) != set(queries):
        raise ValueError("detector set changed")
    address = sorted(queries)
    predicted = np.asarray([p[k] for k in address])
    error = float(abs(predicted - [r[k] for k in address]).max())
    if not error <= clock.PAD or not ((predicted > 0) & (predicted < 1)).all():
        raise ValueError(("unverified forecast", error))
    sign = np.array([y[k] for k in address])
    base, straight, turn = predicted.T
    return dict(
        **stats,
        max_error=error,
        plus=int((sign > 0).sum()),
        nominal_plus=float(base.sum()),
        radial=score(base, straight, sign),
        transverse=score(base, turn, sign),
    )


if __name__ == "__main__":
    print(json.dumps({k: calculate(k) for k in clock.FILES}, indent=2, allow_nan=False))
