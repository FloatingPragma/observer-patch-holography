"""Last two local colour reports versus a past separation."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.sparse import eye, kron

from . import steady_pair as s

RIVAL = (1, 5, 4, 1, 4, 1, 5, 1, 1, 1)


def banks(g):
    words = g.data[0]
    cuts = ((words == 1).cumsum(1) == 3) & ((words == 5).cumsum(1) == 1)
    neutral = cuts.any(axis=1)
    assert neutral.sum() == 720
    ends = (words[:, -2:] == 1).all(1)
    # Project onto the even sign of the two rightmost positive ranks.
    q, b = np.linalg.eigh((np.eye(5) + g.signs[-1]) / 2)
    assert sum(q > 0.5) == 2
    e = kron(eye(len(words), format="csr")[ends], b[:, q > 0.5].T, format="csr")
    det = kron(eye(len(words)), g.det[:, None], format="csr")
    return e, det, neutral, ends


def read(mounted=False):
    raw = Path(s.__file__).with_suffix(".json").read_bytes()
    ref = json.loads(raw)
    route = s.wiring(mounted)
    assert all(ref[k] == v for k, v in route.items())
    g = s.Guide()
    (words, *_), v = s.source()
    e, det, neutral, ends = banks(g)
    i = np.flatnonzero((words == RIVAL).all(axis=1)).item()
    assert neutral[i] and ends[i]
    u = [g.layer(x) for x in s.LAYERS]
    probes = []
    for step in u:
        x = e @ v
        y = v.reshape(-1, 5, 2)[ends].reshape(-1, 2)
        same = x.conj().T @ x / 2
        wrong = (y.conj().T @ y - same) / 2
        probes.append(dict(same=s.meter(same), cyclic=s.meter(wrong)))
        v = step @ v
    back = e
    limits = []
    for lag in range(13):
        if lag:
            back = back @ u[(1 - lag) % 4]
        if lag == 12:
            old = float(np.linalg.norm(back @ det[:, i].toarray()) ** 2 / 2)
            break
        x = back @ det
        row = {}
        for name, block in [("neutral", x[:, neutral]), ("ranks", x)]:
            if name == "ranks" and lag > 8:
                continue
            gram = block.conj().T @ block
            row[name] = float(abs(gram).sum(1).max() / 2)
        limits.append(row)
    return dict(
        **route,
        source_sha256=sha256(raw).hexdigest(),
        unit=s.UNIT,
        probes=probes,
        limits=limits,
        rival=list(RIVAL),
        earlier=round(old * s.UNIT),
    )


verify = s.replay("probes", "earlier")
if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
