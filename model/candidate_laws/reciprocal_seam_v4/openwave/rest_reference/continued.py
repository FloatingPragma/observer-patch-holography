"""Uninterrupted flight. Bound every later compact signal from one measured stop."""

import json
import os
from hashlib import sha256
from pathlib import Path

import numpy as np

from . import outgoing as o
from . import passage as p


def defect(pair, single, start):
    """Norm of the one-layer error after restricting a free product to x<y<z."""
    x, y = p.coordinates(2)
    j = (y % 2 == start) & (y < p.N - 1)
    right = y[j] + 1
    low = pair[j]
    high = pair[right * (right - 1) // 2 + x[j]]
    a = 0.5 - 0.5j
    b = 0.5 + 0.5j
    return low * single[right] - (a * low + b * high) * (
        a * single[right] + b * single[right - 1]
    )


def rates(pair, single):
    x, y = p.coordinates(2)
    # Unnormalized free probabilities restricted to x<y<z. Only these
    # contribute after applying J, including in the complementary outcome.
    tail = np.r_[np.cumsum(abs(single[::-1]) ** 2)[::-1], 0.0]
    w = abs(pair) ** 2
    tot = float(w @ tail[y + 1])
    small = w * (y - x <= 4)
    return np.array(
        [tot, float(small @ tail[y + 1]), float(small @ tail[np.minimum(y + 10, p.N)])]
    )


def bound(r, extra, ldc):
    v, _ = o.release(r["split"], r["d"], r["sweep"], ldc)
    x, y, z = p.indices()
    code = x + y * (y - 1) // 2
    m = np.zeros((p.N * (p.N - 1) // 2, p.N), complex)
    m[code, z] = v
    _, basis = np.linalg.eigh(m.conj().T @ m)
    h = basis[:, -1]
    pair = m @ h
    single = h.conj()
    delta = float(np.linalg.norm(v - pair[code] * single[z]))
    loss = 0.0
    rows = []
    for k in range(extra + 1):
        if k:
            for start in (0, 1):
                loss += float(np.linalg.norm(defect(pair, single, start)))
                pair = o.rotate(pair, 2, (start,))
                single = o.rotate(single, 1, (start,))
        margin = delta + loss
        total, close, far = rates(pair, single)

        def limits(hit):
            lo = max(
                0.0,
                1 - (np.sqrt(max(0.0, total - hit)) + margin) ** 2,
                max(0.0, np.sqrt(hit) - margin) ** 2,
            )
            hi = min(
                1.0,
                (np.sqrt(hit) + margin) ** 2,
                1 - max(0.0, np.sqrt(max(0.0, total - hit)) - margin) ** 2,
            )
            return [float(lo), float(hi)]

        record = dict(k=k, residual=loss, close=limits(close), separated=limits(far))
        if k in (0, 40, 78):
            trial = p.flight(v, 3, k, ldc) if k else v
            hit = y - x <= 4
            actual = []
            for name, mask in (("close", hit), ("separated", hit & (z - y >= 10))):
                rate = float(np.linalg.norm(trial[mask]) ** 2)
                a, b = record[name]
                assert a - 1e-10 <= rate <= b + 1e-10
                actual.append(rate)
            record["direct"] = actual
        rows.append(record)
    return dict(d=r["d"], split=r["split"], initial_error=delta, stops=rows)


def read(mounted=False, ldc=None):
    raw = Path(o.__file__).with_suffix(".json").read_bytes()
    prior = json.loads(raw)
    assert p.step.wire(mounted)["manifest_sha256"] == prior["manifest"]
    trials = [bound(r, 78, ldc) for r in prior["results"]]
    return dict(
        manifest=prior["manifest"],
        outgoing_sha256=sha256(raw).hexdigest(),
        trials=trials,
    )


if __name__ == "__main__":
    p.cli(lambda mounted: read(mounted, os.getenv("LDC_ROOT")), __file__)
