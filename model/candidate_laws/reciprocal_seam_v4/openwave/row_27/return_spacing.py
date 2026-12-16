"""Two independent drives on one continuing Level 3 field per mirror setting."""

from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

from ..joint_field import sphere_input

OUT = Path(__file__).with_suffix(".json")
GAP = 4096
GAIN = 0.25
ARMS = tuple(product((-1, 1), (-1, 1), (0, 1)))


def replay(chart, mirror, cancel=False):
    """All eight arm means. Mirror fixed for the whole run, including the gap."""
    entries = [(k, i, s) for i, face in enumerate(chart.curl) for k, s in face.items()]
    seam, face, sign = zip(*entries, strict=True)
    c = csr_matrix((sign, (seam, face)), shape=(len(chart.seams), len(chart.areas)))
    h = (c.T @ c).tocsr() / 3
    a, b, on = np.array(ARMS).T
    q = np.zeros((len(chart.areas), len(ARMS)))
    p = np.zeros_like(q)
    d = 1 / (3 * np.asarray(chart.areas, dtype=float))
    bound = d.copy()
    bound[mirror] += GAIN
    radius_bound = float(max(bound * np.asarray(abs(h).sum(axis=1)).ravel()))
    signals = []
    q[127] += 0.1 * a
    for step in range(1, GAP + 6):
        if step == GAP + 1:
            q[127] += 0.1 * b
            if cancel:
                q[128] -= 0.2 * b
        p -= h @ q
        q += d[:, None] * p
        q[mirror] += GAIN * on * p[mirror]
        if step <= 5 or step >= GAP:
            signals.append(p[127].copy())
    raw = np.array(signals)
    parity = 2 * on - 1
    return dict(
        mirror=mirror,
        cancel_second=cancel,
        row_bound=radius_bound,
        raw_127=raw.tolist(),
        first=(raw[:5] @ (a * parity) / 0.4).tolist(),
        second=(raw[6:] @ (b * parity) / 0.4).tolist(),
        previous_at_second_send=float(raw[5] @ (a * parity) / 0.4),
        second_before_launch=float(raw[5] @ (b * parity) / 0.4),
    )


def report():
    chart, _, _, src = sphere_input.build(False)
    return dict(
        source=src,
        observer=346,
        relay=84,
        sends=[0, GAP],
        gain=GAIN,
        signs_and_mirror=[list(arm) for arm in ARMS],
        stops=[*range(1, 6), *range(GAP, GAP + 6)],
        cases=[replay(chart, 41), replay(chart, 40), replay(chart, 40, True)],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
