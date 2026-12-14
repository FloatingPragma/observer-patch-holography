"""Can a finite local receiver exchange the conserved price of a mobile nine?"""

from itertools import combinations

import numpy as np

from . import matched_receiver as m

UNIT = 10**12


def probes():
    eye = np.eye(3)
    return np.column_stack(
        [
            *eye,
            *[
                (a + phase * b) / np.sqrt(2)
                for a, b in combinations(eye, 2)
                for phase in (1, 1j)
            ],
        ]
    )


def groups(data, start):
    """Six positives inside. The same boundary cuts on each selected word."""
    w, _, _, cuts = data
    mask = np.all(w[:, start : start + 6] == 1, axis=1)
    records = {}
    for i in np.flatnonzero(mask):
        left = int(cuts[i, start]) - 1
        records.setdefault(left, []).extend([(int(i), 0), (int(i), 1)])
    return [r for r in records.values() if len(r) >= 3]


def witness(data, y, start):
    w = data[0]
    trials = []
    for group in groups(data, start):
        for ids in combinations(group, 3):
            if len({j for _, j in ids}) < 2:
                continue
            matrix = np.array([y[i, :, j] for i, j in ids]) / np.sqrt(2)
            overlap = max(
                abs(np.vdot(matrix[a], matrix[b]))
                for a, b in combinations(range(3), 2)
                if ids[a][1] != ids[b][1]
            )
            ev = np.linalg.svd(matrix, compute_uv=False)[-1] ** 2
            score = int(min(overlap, ev) * 1e10)
            trials.append((score, ids))
    score, ids = max(trials)
    assert score > 0
    matrix = np.array([y[i, :, j] for i, j in ids]) / np.sqrt(2)
    rates = np.sum(abs(matrix.T @ probes()) ** 2, axis=0)
    return dict(
        settings=[[j + 1, "".join(str(q) for q in w[i])] for i, j in ids],
        probabilities=np.rint(UNIT * rates).astype(np.int64).tolist(),
    )


def panel(data, y):
    g = m.c.Positive(data)
    stops = []
    for layer in m.s.LAYERS:
        stops.append([witness(data, y, start) for start in range(5)])
        y = (g.layer(layer) @ y.reshape(-1, 2)).reshape(-1, 5, 2)
    return stops


def read(mounted=False):
    n = panel(*m.c.mobile.lift()[:2])
    keep = m.c.basis()[-1][:2]
    p = panel(*m.c.lift(np.column_stack([v for _, _, v in keep])))
    return dict(source=m.header(mounted), unit=UNIT, N=n, P=p)


verify = m.s.replay("N", "P")
if __name__ == "__main__":
    m.s.p.e.cli(read, __file__, verify=verify)
