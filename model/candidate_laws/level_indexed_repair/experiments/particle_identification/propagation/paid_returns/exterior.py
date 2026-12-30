"""An integer check of which local books transfer to complete spheres."""

from functools import cache
from pathlib import Path
from runpy import run_path
import gzip

import numpy as np


HERE = Path(__file__).resolve().parent
test = run_path(str(HERE / "detour.py"))
reader = test["reader"]
runs = reader["runs"]


@cache
def tile():
    n = 4**6
    screen = runs["Screen"](6)
    return screen.across[:n], screen.back[:n]


def enclose(a, use, radius=12, limit=320):
    """Bracket incoming counts per contact. Known directions in a local ball."""
    near, back = tile()
    n = len(near)
    # The only exterior used in the proof is an upper and lower input per side.
    out = near >= n
    live = a.active[:a.sink:2]
    assert np.array_equal(live, np.arange(n) % 257 != 139)
    assert np.array_equal(live, a.active[1:a.sink:2])
    assert np.all((1 <= a.stock[a.active]) & (a.stock[a.active] <= 4))
    surplus = a.stock[:-1].reshape(n, 2).T - 1
    assert all(not out[u // 2].any() and a.active[u] for u in use)
    peers = np.minimum(near, n)
    fixed = np.zeros(a.sink + 1, bool)
    fixed[list(use)] = True
    for _ in range(radius):
        fixed |= a.active & fixed[a.near].any(axis=1)
    bias = np.zeros((2, 2, n, 3), dtype=np.int32)
    for lane in (0, 1):
        ids = np.minimum(2 * near + 1 - lane, a.sink)
        position = (back - a.hand[ids]) % 3
        bias[0, lane] = np.where(fixed[ids], 2 - position, 0)
        bias[1, lane] = np.where(fixed[ids], 2 - position, 2)
        bias[:, lane, out] = 0

    # Last entry supplies either no input or one unit at each exterior contact.
    counts = np.zeros((2, 2, n + 1), dtype=np.int32)
    pending = dict(use)
    for t in range(limit):
        lane = t % 2
        inputs = (counts[:, 1-lane, peers] + bias[:, lane]) // 3
        current = counts[:, lane, :n]
        current[:] = np.minimum(current + 3, surplus[lane] + inputs.sum(axis=2)) * live
        counts[1, lane, n] += 3
        for u in list(pending):
            if u % 2 != lane:
                continue
            h = u // 2
            if (inputs[0, h] != inputs[1, h]).any():
                return None
            if current[0, h] + int(inputs[0, h].sum()) >= pending[u]:
                del pending[u]
        if not pending:
            return t + 1, int(fixed.sum())
    return None


def cases():
    for suite, module in (("primary", reader), ("branches", test)):
        book = module["runs"]["ARCHIVE"]
        _, sizes = module["check"](gzip.decompress(book.read_bytes()))
        for key, use in sizes.items():
            if suite == "primary":
                source, skip, reverse, mute = key
                if source == 1169:
                    continue
                twin = source, skip, not reverse, mute
            else:
                case, skip, reverse = key
                twin = case, skip, not reverse
            if reverse:
                continue
            # Door counts and cyclic issue orders ignore the receiver priority.
            need = {u: max(size, sizes[twin][u]) for u, size in use.items()
                    if size or sizes[twin][u]}
            yield key, module["runs"]["opening"](*key), need


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    for key, opening, use in cases():
        result = enclose(opening, use)
        assert result is not None, key
        print(key[:2], len(use), max(use.values()), result)
