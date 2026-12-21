"""What a blind terminal phase reader can distinguish after summing the waits."""

from collections import Counter
from itertools import pairwise
import json
from math import asin, exp, sqrt
import numpy as np

from .price import (
    A,
    B,
    HERE,
    contrast,
    corrected,
    law,
    paths,
    prepare,
    return_calibration,
    same,
)

OTHER = (8, 3, 2, 9, 19, 5, 15, 6, 0, 4, 7, 17, 12, 13, 18)


def phase_only(observations, theta):
    z, w = map(contrast, observations)
    angle = np.angle(z / w)
    picked = round(float(angle / (2 * theta)))
    return picked, abs(float(angle - 2 * theta * picked)), min(abs(z), abs(w))


def study():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = law.graph()
    theta = return_calibration.verify()["angle"]
    ports = {
        tuple(e): int(k)
        for e, k in zip(graph[0].pair.tolist(), graph[0].port, strict=True)
    }
    q0 = prepare(graph, 1).reserve2.copy()
    q0[3] -= 1
    q0[8] += 1
    hits = Counter()
    worst = (0, ())
    floor = 1.0
    named = {}
    for route, n in paths.routes(8, 18):
        m = [int(q0[i]) for i in route[1:]]
        p = [ports[tuple(sorted((i, j)))] for i, j in pairwise(route)]
        gains = [
            int(i < j) - int(j < i) if {i, j} in ({0, 1}, {1, 2}) else 0
            for i, j in pairwise(route)
        ]
        probe = []
        for s in (1, -1):
            d = [2 - 4 * s * x for x in gains]
            d[-1] -= 4
            q = [39 - sum(d[:j]) // 2 for j in range(len(d))]
            probe.append(corrected(d, q, m, p, theta)[1])
            if route in (A, B, OTHER) and s == 1:
                named[str(route)] = dict(
                    half_bill=sum(d),
                    transfers=len(d),
                    ports=p,
                    partners=m,
                    mean=sum(exp(law.BETA * (r / 2 - law.GAMMA)) for r in m),
                    contrast=contrast(probe[0]).real,
                )
        picked, err, visible = phase_only(probe, theta)
        assert picked == -sum(gains)
        hits[picked] += n
        worst = max(worst, (err, route))
        floor = min(floor, visible)
    assert sum(hits.values()) == paths.TREES
    assert sum(k * n for k, n in hits.items()) * 30 == -paths.TREES
    assert all(row["half_bill"] == 24 for row in named.values()) and len(named) == 3
    assert floor > 0.0097 and worst[0] < 0.159
    error = 2 * asin(sqrt(2) * 0.00025 / 0.0097)
    assert 0.159 + error + 5 * 0.005 < theta
    return dict(
        signed_masses={str(k): n for k, n in sorted(hits.items())},
        mean="-1/30",
        largest_bias=worst[0],
        example=list(worst[1]),
        smallest_contrast=floor,
        score_angular_error=error,
        matched_bill=named,
    )


if __name__ == "__main__":
    data = study()
    file = HERE / "rounded.json"
    if not file.exists():
        file.write_text(json.dumps(data, indent=2) + "\n")
    assert same(data, json.loads(file.read_text()))
    print(data)
