"""Second replay via trigonometric contact turns and direct displacement exposure."""

import json
from pathlib import Path
import sys

import numpy as np
from scipy.sparse.csgraph import shortest_path

from ...chime import ports, sphere
from ...unison.versions import THETA
from ...unison_spindle.law import RATIO
from ...unison_weave.law import FACE, PLUS, TEST, colours
from ..compass import late
from ..radial import project
from .forecast import GRID, ROBUST, SHIFTS
from .score import SIGNS, read


def separate(info, tape, f):
    """No use of the indexed slots, last-trigger mask or original eigenvectors."""
    T = len(tape["lab"])
    n = len(info["faces"])
    homes = f["homes"]
    code = sphere._codes(info).reshape(n, T, 3)
    post = code // 3 % 3
    np.testing.assert_array_equal(homes, np.where(post[:, -1, 2] == 1)[0])
    change = np.any(code // 27 != post, axis=2)
    reset = np.max(change[homes] * np.arange(1, T + 1), axis=1)
    np.testing.assert_array_equal(reset, f["reset"])
    vec, vals, edges = project.frame(info, check=True)[:3]
    i, j = edges.T
    graph = np.zeros((n, n))
    graph[i, j] = graph[j, i] = 1
    delays = shortest_path(graph, unweighted=True, method="D").max(axis=1) + 1
    np.testing.assert_array_equal(T + delays[homes], f["seal"])
    delta = post[:, late.FIRST - 1 : -1, 2].T.astype(int) - info["initial_loads"]
    potential = (delta @ vec[:, :3] / vals[:3]) @ vec[:, :3].T
    peers = np.asarray(info["neighbors"])[homes]
    q = np.sum((potential[:, homes, None] - potential[:, peers]) ** 2, axis=2) * n / 24
    mean = np.sum((potential[:, i] - potential[:, j]) ** 2, axis=1) / 12
    addresses = np.full((n, n), -1)
    addresses[i, j] = addresses[j, i] = np.arange(len(edges))
    ordered = tape["lab"][:, homes]
    ids = addresses[homes[:, None], ordered]
    if np.any(ids < 0):
        raise ValueError("missing seam")
    # Identify each seam by its two common corners, independent of mesh setup.
    palette = colours(info["level"])
    axes = []
    for a, b in edges:
        u, v = set(info["faces"][a]).intersection(info["faces"][b])
        axes.append(FACE[(palette[u] ^ palette[v]) - 1])
    side = (tape["lo"] - tape["hi"]) * np.sqrt(1 / 3) / 2
    angles = (
        np.where(homes[:, None] < ordered, 1, -1)
        * side[np.arange(T)[:, None, None], ids]
    )
    return np.asarray(axes)[ids], angles, q, mean


def direct(f, port, angle, q, mean, rotated):
    """Check every unrotated gate or every shift on three fixed paths."""
    T = len(port)
    if rotated:
        indices = [0, len(f["choose"]) // 2, len(f["choose"]) - 1]
        col = f["choose"][indices]
        b = np.r_[0.0, ROBUST, ROBUST]
        count = SHIFTS
    else:
        col = np.arange(len(f["homes"]))
        b = np.r_[0.0, GRID, GRID]
        count = 1
    mask = np.arange(len(b)) > len(b) // 2
    homes, reset = f["homes"][col], f["reset"][col]
    live = np.arange(late.FIRST, T)[:, None] >= reset
    power = np.c_[(q[:, col] * live).sum(0), (mean[:, None] * live).sum(0)]
    np.testing.assert_allclose(power, f["accumulated"][col], atol=1e-7, rtol=0)
    n = len(col)
    offsets = angle[:, col, :, None].repeat(count, axis=-1)
    if rotated:
        for r, h in enumerate(reset):
            first = max(late.FIRST, h)
            a = offsets[first:, r, :, 0].flatten()[:count]
            start = np.argmin(abs(a))
            assert f["position"][indices[r]] == start
            for pos in range(count):
                mark = np.sign(a) * np.roll(abs(a), pos - start)
                for k, x in enumerate(mark):
                    offsets[first + k // 3, r, k % 3, pos] = x
    v = np.broadcast_to(PLUS[None, None, :, None], (n, count, 5, len(b))).copy()
    axis = ports.N[1]

    def step(theta):
        aligned = np.einsum("nrik,i,j->nrjk", v[:, :, :3], axis, axis)
        v[:, :, :3] = (
            aligned + (v[:, :, :3] - aligned) * np.exp(-1j * theta)[:, None, None, :]
        )
        v[:, :, 3:] *= np.exp(-1j * theta * RATIO)[:, None, None, :]

    for k in range(T):
        beta = np.ones((n, 1)) * THETA
        if k >= late.FIRST:
            t = k - late.FIRST
            beta = THETA / (1 + b * np.where(mask, mean[t], q[t, col, None]))
        step(beta)
        for slot in range(3):
            a = offsets[k, :, slot, :, None, None]
            h = ports.H[port[k, col, slot], None]
            v = (np.eye(5) + 1j * np.sin(a) * h + (np.cos(a) - 1) * (h @ h)) @ v
        v[reset > k] = PLUS[:, None]

    y = TEST[homes % 2].conj()
    if not rotated:
        stopped = abs(np.einsum("hi,hi->h", y, v[:, 0, :, 0])) ** 2
        np.testing.assert_allclose(stopped, f["skip"], atol=1e-10, rtol=0)
    step(THETA * (f["seal"][col] - T)[:, None])
    err = []
    for phi in [0.0, np.pi / 2, np.pi] if rotated else [0.0]:
        view = y.copy()
        view[:, :3] *= np.exp(1j * phi)
        result = abs(np.einsum("hi,hrik->hkr", view, v)) ** 2
        if rotated:
            expected = f["tables"][indices] @ np.array([1, np.cos(phi), np.sin(phi)])
        else:
            expected = f["prob"][:, :, None]
        err.append(float(abs(expected - result).max()))
    if max(err) > 1e-8:
        raise ValueError("out of tolerance")
    return max(err)


def audit(root):
    signs = json.loads(SIGNS.read_bytes())["signs"]
    with np.load(SIGNS.with_suffix(".npz")) as src:
        proofs = dict(src)
    for key, f in read():
        views = late.deliveries(key, root)
        info, tape = next(views)
        values = separate(info, tape, f)
        d1 = direct(f, *values, False)
        d2 = direct(f, *values, True)
        with np.load(root / key / "versions.npz") as book:
            h = f["homes"]
            np.testing.assert_array_equal(proofs[key + "-local"], book["local_root"][h])
            np.testing.assert_array_equal(proofs[key + "-active"], book["active_root"])
            np.testing.assert_array_equal(
                book["hand"][book["seal"][h] - 1, h], [signs[key][str(j)] for j in h]
            )
        print(key, d1, d2, flush=True)


if __name__ == "__main__":
    audit(Path(sys.argv[1]))
