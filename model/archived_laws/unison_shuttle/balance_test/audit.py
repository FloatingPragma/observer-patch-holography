"""Receiver 1279's paired hand audit using individual reset-to-report paths.

From the repository root run

    python -m model.candidate_laws.unison_shuttle.balance_test.audit \\
        ../temp/shuttle-20261219/balance_test/audit \\
        ../runs/shuttle-L3-{717002,818010,919006,1020040,1130007,1240030}

Pass --blocks before the output directory to include the two complex
amplitudes in each destination's detector basis, p = |u + v|².
Only shared active reports enter. The link calculation applies the calibrated
connection update to measured opening differences and reported transfers.
"""

from pathlib import Path
import sys

import numpy as np

from ...chime import ports, sphere
from ...unison_loom import connection
from ...unison_spindle import clock
from ...unison_weave.law import PLUS, setup
from . import delivery

WIDTH = 22
FIELDS = ("t", "i", "j", "q", "first", "sign", "p")


def intervals(info, tape):
    """Read both ends of every eligible transfer and trace each origin back."""
    n = len(info["faces"])
    if info["passes"] < WIDTH:
        raise ValueError("incomplete prefix")
    code = sphere._codes(info).reshape(n, -1, 3)[:, :WIDTH].transpose(1, 0, 2)
    old = code.astype(int) // 27
    new = code // 3 % 3
    delta = new - old
    changed = delta != 0
    odd = (old + code // 9 % 3) % 2 == 1
    counts = changed.sum(axis=2)
    lab = tape["lab"][:WIDTH]
    paths = []
    for t, i, k in zip(*np.nonzero(changed & odd), strict=True):
        t, i, k = int(t), int(i), int(k)
        j = int(lab[t, i, k])
        if t == 0 or counts[t, i] != 1 or counts[t, j] != 1:
            continue
        mirror = int(np.flatnonzero(lab[t, j] == i).item())
        assert delta[t, j, mirror] == -delta[t, i, k]
        assert new[t, j, mirror] == old[t, i, k] and new[t, i, k] == old[t, j, mirror]
        q = int(old[t, i, k]) - 1
        assert (q == 0) != (old[t, j, mirror] == 1)
        resets = np.flatnonzero(counts[:t, i])
        first = int(resets[-1]) + 1 if resets.size else 0
        assert (old[first:t, i] == q + 1).all()
        paths.append((t, i, j, q, first, k, mirror))
    trips = {(t, i, j) for t, i, j, *_ in paths}
    assert len(trips) == len(paths) and all((t, j, i) in trips for t, i, j in trips)
    return paths, counts != 0, delta


def settings(info, tape, delta):
    mesh = connection.Mesh(info)
    lo, hi = tape["lo"][:WIDTH], tape["hi"][:WIDTH]
    n = len(info["faces"])
    lab = tape["lab"][:WIDTH]
    low, high = mesh.ends.T
    addresses = np.full((n, n), -1, dtype=int)
    addresses[low, high] = addresses[high, low] = np.arange(len(low))
    ids = addresses[np.arange(n)[None, :, None], lab]
    assert (ids >= 0).all()

    # Electric proxy at the origin, from strictly preceding openings.
    y2 = ((lo + hi) / 2) ** 2
    sample = np.take_along_axis(y2[:, None, :], ids, axis=2)
    intensity = np.zeros((WIDTH, n))
    for t in range(1, WIDTH):
        intensity[t] = np.maximum(0, sample[max(0, t - 8) : t].mean((0, 2)) - 3)
    u = intensity / (3 + intensity)
    theta = clock.LOW * (
        1 + u[:, :, None] * np.array([0, 0, 0, -1, -0.5, -0.25, 0.5, 1])
    )
    theta[:, :, 1:3] = [0, clock.LOW / 2]

    # Compute the port rotations from H^3 = H. Cross-check the gain with
    # the opposite endpoint, then propagate links only through this prefix.
    generator = ports.H[setup(info)[-1]]
    angle = (lo - hi)[:, :, None, None] / np.sqrt(12)
    pulse = np.eye(5) + 1j * np.sin(angle) * generator
    pulse += (np.cos(angle) - 1) * (generator @ generator)
    links = [pulse[0]]
    memory = np.zeros_like(links[0])
    for t in range(WIDTH - 1):
        a = np.argmax(lab[t, low] == high[:, None], axis=1)
        b = np.argmax(lab[t, high] == low[:, None], axis=1)
        gain = -delta[t, high, b]
        np.testing.assert_array_equal(gain, delta[t, low, a])
        link, memory = mesh.step(links[-1], memory, gain)
        links.append(link)
    return theta, ids, pulse, links


def path_amplitudes(path, lab, theta, ids, pulse, links):
    t, i, j, _, first, k, mirror = path
    h = np.tile(PLUS[:, None], (1, theta.shape[-1]))

    def rotate(x, r, home, slot):
        u = pulse[r, ids[r, home, slot]]
        return (u if home < lab[r, home, slot] else u.conj().T) @ x

    for r in range(first, t + 1):
        axis = clock.AXIS @ h[:3]
        h[:3] = axis + (h[:3] - axis) * np.exp(-1j * theta[r, i])
        h[3:] *= np.exp(-1j * clock.RHO * theta[r, i])
        for slot in range(k + 1 if r == t else 3):
            h = rotate(h, r, i, slot)
    crossing = links[t][ids[t, j, mirror]]
    h = (crossing if i < j else crossing.conj().T) @ h
    for slot in range(mirror + 1, 3):
        h = rotate(h, t, j, slot)
    if np.max(abs(np.linalg.norm(h, axis=0) - 1)) > 1e-10:
        raise ValueError("norm drift")
    phase = -1j if j % 2 else 1
    u, v = h[0], phase * h[3]
    return (abs(u + v) ** 2 / 2).tolist(), u / np.sqrt(2), v / np.sqrt(2)


def predict(info, tape, hands, *, blocks=False):
    paths, firing, delta = intervals(info, tape)
    args = settings(info, tape, delta)
    amplitudes = [path_amplitudes(path, tape["lab"], *args) for path in paths]
    np.testing.assert_array_equal(firing, abs(hands[:WIDTH]))
    rows = []
    for (t, i, j, q, first, _, _), (p, u, v) in zip(paths, amplitudes, strict=True):
        row = (t + 1, i, j, q, first + 1, int(hands[t, j]), p)
        rows.append((*row, u, v) if blocks else row)
    return sorted(rows)


def audit(root, seed, out, *, blocks=False):
    pin = delivery.PINS[delivery.ROOTS.index(seed)][1] / "manifest.json"
    if (root / "manifest.json").read_bytes() != pin.read_bytes():
        raise ValueError("archive order")
    info, tape, hands, digest = delivery.open_copy(root, 1279)
    rows = predict(info, tape, hands, blocks=blocks)
    fields = (*FIELDS, "u", "v") if blocks else FIELDS
    values = dict(zip(fields, map(np.array, zip(*rows, strict=True)), strict=True))
    if blocks:
        np.testing.assert_allclose(
            abs(values["u"] + values["v"]) ** 2, values["p"], atol=1e-14, rtol=0
        )
    np.savez_compressed(out / f"{seed}.npz", **values)
    print(seed, digest, len(rows), "hand signs", flush=True)


if __name__ == "__main__":
    blocks = sys.argv[1] == "--blocks"
    args = sys.argv[2:] if blocks else sys.argv[1:]
    out = Path(args[0])
    out.mkdir(parents=True, exist_ok=True)
    for seed, root in zip(delivery.ROOTS, args[1:], strict=True):
        audit(Path(root), seed, out, blocks=blocks)
