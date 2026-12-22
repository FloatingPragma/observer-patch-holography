"""Read reset positions, incident pulse records, timing and dipole costs only."""

import json
from pathlib import Path
import sys

import numpy as np

from ...chime import ports
from ...unison.versions import THETA
from ...unison_spindle.law import BASIS, FREQUENCIES
from ...unison_weave.law import PLUS
from ..compass import archive, late
from .delivery import HERE, PLAN, STARTS

GRID = [-1e-3, -1e-4, -1e-5, -1e-6, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 0.1]
ROBUST = GRID[-3:]
SHIFTS = 16
P = BASIS.conj().T @ ports.P @ BASIS
Q = BASIS.conj().T @ ports.Q @ BASIS
OPEN = BASIS.conj().T @ PLUS
VIEW = HERE / "view"


def independent(data):
    homes, reset, stop = data["homes"], data["reset"], len(data["port"])
    eligible = 3 * (stop - np.maximum(reset, late.FIRST)) >= SHIFTS
    active = set(homes[eligible].tolist())
    adjacent = {i: set(data["links"][i].tolist()) for i in active}
    selected = []
    while active:
        j = min(active, key=lambda i: (len(active & adjacent[i]), i))
        selected.append(j)
        active -= adjacent[j] | {j}
    return np.searchsorted(homes, sorted(selected))


def markers(angle, reset):
    """Conditional settings at the first 16 contacts of each late suffix."""
    start = np.maximum(reset, late.FIRST)
    index = 3 * start[:, None] + np.arange(SHIFTS)
    raw = angle.transpose(1, 0, 2).reshape(len(reset), -1)
    actual = np.take_along_axis(raw, index, axis=1)
    mag = np.abs(actual)
    if np.any(np.diff(np.sort(mag), axis=1) == 0) or np.any(mag == 0):
        raise ValueError("ties")
    position = mag.argmin(axis=1)
    shifts = position[:, None, None] + np.subtract.outer(
        np.arange(SHIFTS), np.arange(SHIFTS)
    )
    turns = (
        np.sign(actual)[:, :, None]
        * mag[np.arange(len(mag))[:, None, None], shifts % SHIFTS]
    )
    np.testing.assert_array_equal(turns[np.arange(len(mag)), :, position], actual)
    return start, turns, position


def pulse(port, angle):
    c = np.expm1(1j * angle)[..., None, None]
    return np.eye(5) + c * P[port] + c.conj() * Q[port]


def propagate(data, rotate=False):
    choose = independent(data) if rotate else np.arange(len(data["homes"]))
    homes, reset = data["homes"][choose], data["reset"][choose]
    port, angle = (data[k][:, choose] for k in ("port", "angle"))
    T, n = port.shape[:2]
    local, mean = data["q"][:, choose], data["mean"]
    grid = np.asarray(ROBUST if rotate else GRID)
    count = 1 + 2 * len(grid)
    R = SHIFTS if rotate else 1
    if rotate:
        start, marks, position = markers(angle, reset)
    # Physical forecast columns: unit, local grid, common grid. At the
    # nominal point also carry exact tangents for local, mean, constant.
    cols = count + (0 if rotate else 3)
    v = np.broadcast_to(OPEN[None, :, None, None], (n, 5, cols, R)).copy()
    v[:, :, count:] = 0
    unit = np.ones((n, cols))
    delay = data["seal"][choose] - T
    if not np.all(delay > 0):
        raise ValueError("empty delivery")
    omega = -1j * THETA * FREQUENCIES[:, None]
    for i in range(T):
        if i >= late.FIRST:
            j = i - late.FIRST
            unit[:, 1 : 1 + len(grid)] = 1 / (1 + local[j, :, None] * grid)
            unit[:, 1 + len(grid) : count] = 1 / (1 + mean[j] * grid)
            if not rotate:
                # The RHS is before this write's free turn.
                dq = np.stack((local[j], np.full(n, mean[j]), np.ones(n)), axis=1)
                v[:, :, count:, 0] -= omega * v[:, :, 0, 0, None] * dq[:, None]
        if np.any(unit <= 0):
            raise ValueError("nonpositive rate")
        v *= np.exp(omega * unit[:, None, :])[..., None]
        gates = pulse(port[i], angle[i])
        contact = gates[:, 2] @ gates[:, 1] @ gates[:, 0]
        if rotate:
            offset = 3 * (i - start)
            cut = np.flatnonzero((offset >= 0) & (offset < SHIFTS))
            if len(cut):
                marked = v[cut].transpose(0, 3, 1, 2)
                for slot in range(3):
                    label = offset[cut] + slot
                    a = np.where(
                        (label < SHIFTS)[:, None],
                        marks[cut, label % SHIFTS],
                        angle[i, cut, slot, None],
                    )
                    marked = pulse(port[i, cut, slot, None], a) @ marked
                v[cut] = marked.transpose(0, 2, 3, 1)
                contact[cut] = np.eye(5)
        v = (contact @ v.reshape(n, 5, -1)).reshape(n, 5, cols, R)
        # The reset overwrites all previous evolution. In particular
        # predictions never require the transported pre-reset amplitude.
        clear = reset == i + 1
        v[clear, :, :count] = OPEN[:, None, None]
        v[clear, :, count:] = 0
    stopped = (BASIS @ v[:, :, 0])[:, :, 0]
    v *= np.exp(omega * delay[:, None, None])[..., None]
    np.testing.assert_allclose(
        np.sum(abs(v[:, :, :count]) ** 2, axis=1), 1, rtol=0, atol=1e-10
    )
    w = (BASIS @ v.reshape(n, 5, -1)).reshape(v.shape)
    polarity = np.where(homes % 2, -1j, 1)
    a, b = w[:, 0], polarity[:, None, None] * w[:, 3]
    if rotate:
        cross = a * b.conj()
        tables = np.stack(
            [(abs(a) ** 2 + abs(b) ** 2) / 2, cross.real, -cross.imag], axis=-1
        )
        return choose, position, tables
    amps = (a + b)[:, :, 0]
    prob = abs(amps[:, :count]) ** 2 / 2
    grad = (amps[:, 0, None].conj() * amps[:, count:]).real
    # Two charge-even nuisance phases: exp(i gamma sum E) on the doublet.
    at = np.arange(late.FIRST, T)[:, None] >= reset
    accumulated = np.stack([(local * at).sum(0), (mean[:, None] * at).sum(0)], axis=1)
    phase = (a[:, 0, 0] * b[:, 0, 0].conj()).imag
    dp = np.c_[grad, phase[:, None] * accumulated]
    skip = abs(stopped[:, 0] + polarity * stopped[:, 3]) ** 2 / 2
    return prob, dp, skip, accumulated


def forecast(data):
    prob, dp, skip, accumulated = propagate(data)
    choose, position, tables = propagate(data, rotate=True)
    actual = tables[np.arange(len(choose)), :, position]
    cols = [0] + [1 + GRID.index(r) + s * len(GRID) for s in (0, 1) for r in ROBUST]
    np.testing.assert_allclose(
        actual[:, :, 0] + actual[:, :, 1], prob[choose][:, cols], atol=1e-10, rtol=0
    )
    if not np.all((prob >= 0) & (prob <= 1)):
        raise ValueError("invalid probabilities")
    return dict(
        **{k: data[k] for k in ("homes", "reset", "seal", "gain", "se")},
        stop=len(data["port"]),
        population=len(data["links"]),
        prob=prob,
        dp=dp,
        skip=skip,
        accumulated=accumulated,
        choose=choose,
        position=position,
        tables=tables,
    )


def export(root, dest):
    if archive.digest(HERE / "PLAN.md") != PLAN:
        raise ValueError("changed plan")
    dest.mkdir(parents=True, exist_ok=False)
    for key in STARTS:
        with np.load(root / (key + ".npz")) as data:
            rows = forecast(dict(data))
        print("predicted", key, len(rows["homes"]), len(rows["choose"]), flush=True)
        np.savez_compressed(dest / (key + ".npz"), **rows)
    hashes = {p.name: archive.digest(p) for p in sorted(dest.glob("*.npz"))}
    meta = dict(
        plan=PLAN, sample=archive.digest(archive.ROOT / "manifest.json"), files=hashes
    )
    (dest / "hashes.json").write_text(json.dumps(meta, indent=1) + "\n")


if __name__ == "__main__":
    export(*map(Path, sys.argv[1:]))
