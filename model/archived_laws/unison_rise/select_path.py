"""Choose a duration by reproducing only public allocation decisions."""

from pathlib import Path
import json
import numpy as np
from ..chime import sphere
from ..unison import candidate


def duration(seed, cap=None):
    faces = sphere.sphere(3).tolist()
    n = len(faces)
    rng = np.random.default_rng(seed)
    loads = np.array([0, 1, 1, 1, 1, 1, 2], dtype=np.uint8)[rng.integers(7, size=n)]
    neighbors = sphere.adjacency(faces)
    log = dict(faces=faces, neighbors=neighbors, ballots=rng.permutation(n).tolist())
    visits, order, ind, edges, area = candidate.appointments(log)
    schedule = sphere._layers(order, visits, False)
    rng.normal(size=(2, len(area)))
    time = 0
    while np.any(loads == 0) and np.any(loads == 2):
        u, v = rng.normal(size=(2, len(edges)))
        sphere._pass(loads, schedule, (u[ind] > v[ind]).astype(np.uint8))
        rng.normal(size=3 * len(edges) + 2 * len(area))
        time += 1
        if time == cap:
            return time
    return time


if __name__ == "__main__":
    result = []
    for seed in range(23100, 24100):
        t = duration(seed)
        result.append([seed, t])
        if 34 <= t <= 37:
            break
    if not 34 <= result[-1][1] <= 37:
        # A value of 38 in this extension means at least 38. The exact
        # earlier search is kept to make the unsuccessful attempt visible.
        for seed in range(24100, 28100):
            t = duration(seed, cap=38)
            result.append([seed, t])
            if 34 <= t <= 37:
                break
    print(len(result), result[-1])
    Path(__file__).with_suffix(".json").write_text(json.dumps(result, indent=2) + "\n")
