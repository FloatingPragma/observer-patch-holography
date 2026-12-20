"""Can a second meter pay the sign-dependent term at reset? Earlier paired starts."""

import json

import numpy as np

from .. import front, packet
from ..rim import ordinary


def report():
    pairs = alone = 0
    unpaid = {}
    for job, (i, t, h), (other, u, alt) in ordinary.load():
        pairs += 1
        _, a, site, *_ = job
        flipped = h.copy()
        flipped[a, site] *= -1
        if (
            i != other
            or not np.array_equal(flipped, alt)
            or any(not np.array_equal(t[col], u[col]) for col in t)
        ):
            continue
        alone += 1
        w = front._words(i)
        charge = w[:, :, -1] // 3 % 3 - 1
        assert h[a, site] and not charge[a, site]
        q = int(charge[a + 1, site])
        if q:
            assert not h[a + 1, site]
            neighbours = t["lab"][a + 1, site]
            unpaid[ordinary.name(job)] = dict(
                q=q,
                sign=int(h[a, site]),
                words=w[a + 1, site].tolist(),
                neighbours=neighbours.tolist(),
                prior=charge[a, neighbours].tolist(),
                silent=bool(not charge[a, neighbours].any()),
            )
    return dict(
        source=packet.digest(ordinary.BOOK),
        pairs=pairs,
        isolated=alone,
        examples=unpaid,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
