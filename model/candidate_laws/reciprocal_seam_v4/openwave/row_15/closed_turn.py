"""Compare a closed sequence of released copies without a common phase reference."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import one_receiver as r

s = r.s
SAMPLES = (1, 4, 16, 256)


def ports(z):
    a = (1 + np.column_stack([z.real, z.imag])) / 2
    return np.rint(s.UNIT * a).astype(int).tolist()


def polygon(guide, v, m):
    # Contract the expectation of the cyclic permutation on the product of
    # 4m stopped copies. The last overlap closes directly on the first copy.
    x = v.copy()
    loop = np.ones(2, complex)
    for j, links in enumerate(s.LAYERS):
        gate = guide.layer(links, 1 / m)
        for k in range(m):
            y = gate @ x
            dest = v if (j, k) == (3, m - 1) else y
            loop *= np.einsum("ij,ij->j", x.conj(), dest)
            x = y
    assert np.linalg.norm(x - v * np.diag(v.conj().T @ x)) < 1e-10
    return ports(loop)


def read(mounted=False):
    raw = Path(r.__file__).with_suffix(".json").read_bytes()
    prior = json.loads(raw)
    chart = s.wiring(mounted)
    assert all(prior[k] == v for k, v in chart.items())
    g = s.Guide()
    _, v = s.source()
    return dict(
        **chart,
        unit=s.UNIT,
        endpoint_sha256=sha256(raw).hexdigest(),
        divisions=list(SAMPLES),
        cycles=[polygon(g, v, k) for k in SAMPLES],
    )


verify = s.replay("cycles")

if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
