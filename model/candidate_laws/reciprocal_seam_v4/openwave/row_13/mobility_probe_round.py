"""Complete return without preparing the second leg. Include the fully free amplitude."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.sparse import eye

from . import mobility_probe as m

f = m.f
OUT = Path(__file__).with_suffix(".json")


def dot(left, right):
    x, y = f.mul(f.adj(left), right)
    return [[int(a), int(b)] for a, b in zip(x.diagonal(), y.diagonal(), strict=True)]


def launch(w, h):
    idx = 5 * m.words(w, h)
    x = eye(12600, dtype=np.int64, format="csr")[:, idx] * m.Q
    return x, x * 0


def trial(w, steps, h):
    n = len(m.track(h)) - 1
    assert n + len(m.track(9 - h)) + 2 == 37
    start = launch(w, h)
    route = [steps[(2 + j) % 4] for j in range(37)]
    reverse = [[f.adj(op) for op in row[::-1]] for row in route[n:][::-1]]
    assert max(sum(map(len, steps)) for steps in [route[:n], reverse]) <= 78
    a = f.apply(route[:n], start)
    b = f.apply(reverse, start)
    # A single vacancy record, with no internal question, at the intermediate stop.
    packed = np.repeat(w[:, 9 - h] == 0, 5)
    # If all signs and the word are also read at the turn, the opposite passage
    # starts after C. The initial rank ray is then fixed by the observed word.
    back = dot(launch(w, 9 - h), b)
    return dict(
        initial_hole=h,
        turn=n,
        return_at=37,
        free=dot(b, a),
        vacancy=dot(tuple(z[packed] for z in b), tuple(z[packed] for z in a)),
        reverse=[[r, -i] for r, i in back],
    )


def read():
    raw = m.OUT.read_bytes()
    base = json.loads(raw)
    chart = f.s.wiring()
    assert all(base[k] == v for k, v in chart.items())
    result = dict(
        **chart, companion=base["companion"], source=sha256(raw).hexdigest(), unit=m.Q
    )
    for side in "NP":
        data = f.guide(side)
        steps = [list(f.layer(data, row)) for row in f.s.LAYERS]
        result[side] = [trial(data[0], steps, h) for h in (9, 0)]
    return result


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2) + "\n")
