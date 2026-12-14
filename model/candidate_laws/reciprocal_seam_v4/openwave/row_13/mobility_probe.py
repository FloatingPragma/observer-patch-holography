"""First transfer of a complete nine-place charge pattern with three even signs."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.sparse import eye

from . import whole_sweep as f

OUT = Path(__file__).with_suffix(".json")
Q = f.Q


def track(h):
    """Count endpoint-reaching vacancy histories, including all waits."""
    paths = {h: 1}
    leading = [h]
    while 9 - h not in paths:
        row = f.s.LAYERS[(len(leading) + 1) % 4]
        after = paths.copy()
        for k in row:
            for i, j in [(k, k + 1), (k + 1, k)]:
                if i in paths:
                    after[j] = after.get(j, 0) + paths[i]
        paths = after
        leading.append(min(paths) if h else max(paths))
        assert len(leading) <= 22
    assert paths[9 - h] == 1
    return leading


def words(w, h):
    idx = f.select(w) // 5
    return idx[w[idx, h] == 0]


def passage(data, steps, h):
    """Project only on the forced vacancy route. Keep every colour and order."""
    w, _, _, cuts = data
    start = words(w, h)
    end = words(w, 9 - h)
    occupied = np.delete(w[start], h, axis=1)
    assert np.array_equal(occupied, np.delete(w[end], 9 - h, axis=1))
    assert len(start) == 36
    path = track(h)
    x = eye(12600, dtype=np.int64, format="csr")[:, 5 * start] * Q
    y = (x, x * 0)
    for j, hole in enumerate(path[1:]):
        # Restrict the output rows of the last factor at this visit.
        row = steps[(2 + j) % 4]
        y = f.apply([row], y)
        keep = np.repeat(w[:, hole] == 0, 5)
        y = tuple(z.multiply(keep[:, None]).tocsr() for z in y)
    a, b = (z[5 * end].diagonal() for z in y)
    e = (cuts**2).sum(1)
    return dict(
        vacancy=path,
        words=["".join(map(str, row)) for row in occupied],
        electric_delta_108=(e[end] - e[start]).tolist(),
        amplitude=[[int(u), int(v)] for u, v in zip(a, b, strict=True)],
    )


def read():
    raw = OUT.with_name("whole_sweep.json").read_bytes()
    old = json.loads(raw)
    chart = f.s.wiring()
    assert all(old[k] == v for k, v in chart.items())
    result = dict(
        **chart, companion=old["companion"], source=sha256(raw).hexdigest(), unit=Q
    )
    for side in "NP":
        data = f.guide(side)
        steps = [list(f.layer(data, row)) for row in f.s.LAYERS]
        result[side] = [passage(data, steps, h) for h in (9, 0)]
    return result


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2) + "\n")
