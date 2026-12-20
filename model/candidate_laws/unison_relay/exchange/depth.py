"""When does an extra reciprocal degree of freedom have to be visible?"""

import json
import numpy as np

from ...unison_reply import packet
from . import bearing_runs as runs, chart


def cycles(lab):
    """Shortest rings from the recorded partner labels, without screen coordinates."""

    def walks(path):
        if len(path) == 5:
            if path[0] in lab[path[-1]] and path[1] < path[-1]:
                yield tuple(path)
            return
        for b in lab[path[-1]]:
            if b > path[0] and b not in path:
                yield from walks([*path, int(b)])

    return sorted(p for a in range(len(lab)) for p in walks([a]))


def contact_operator(lab, addresses):
    loops = cycles(lab)
    edges = sorted((a, int(b)) for a, peers in enumerate(lab) for b in peers if a < b)
    index = {e: j for j, e in enumerate(edges)}
    c = np.zeros((len(edges), len(loops)), int)
    for j, ring in enumerate(loops):
        for a, b in zip(ring, ring[1:] + ring[:1], strict=True):
            c[index[min(a, b), max(a, b)], j] = 1 if a < b else -1
    np.testing.assert_array_equal(abs(c).sum(1), 2)
    lap = c.T @ c
    # The copied meter address identifies which observed five-cycle reported it.
    owner = {frozenset(ring): j for j, ring in enumerate(loops)}
    ids = [
        owner[frozenset(a for a, row in enumerate(addresses) if label in row)]
        for label in range(len(loops))
    ]
    np.testing.assert_array_equal(sorted(ids), np.arange(len(loops)))
    return lap[np.ix_(ids, ids)]


def force(x):
    return 0.48 * (np.sin(x / 3) + np.sin(x / 2))


def residual(y, z, w, lap):
    return w - (2 * z - y - force(z) @ lap / 3)


def report():
    controls = []
    trials = []
    common = None
    for key, (i, t, h) in runs.load():
        lap = contact_operator(t["lab"][0], i["faces"])
        if common is None:
            common = lap
        np.testing.assert_array_equal(lap, common)
        if key.startswith("sweep-"):
            controls.append(t["rate"][1:4, :, 1])
        else:
            trials.append(t["rate"][1:25][:, :, [1, 3]])
    d = np.array(controls[1::2]) - np.array(controls[::2])
    y, ids, fit = chart.fit(d[:, 0], d[:, 1])
    z, w = 3 * np.arcsin(d[:, 1] / 6), 3 * np.arcsin(d[:, 2] / 6)
    x = force(y)
    r = residual(y, z, w, fit)
    amplitude = np.linalg.norm(r, axis=1)
    overlap = np.sum(r * x, axis=1)
    # A specified extension with one extra coordinate per responsive channel,
    # identity restoring map, and 1/4 off-diagonal block on the responsive space.
    _, s, v = np.linalg.svd(x, full_matrices=False)
    basis = v[s > 1e-8]
    projection = basis.T @ basis
    b = projection / 4
    control = (x @ b) @ b.T
    hidden = np.linalg.norm(x @ b, axis=1)
    np.testing.assert_allclose(np.sum(x * control, axis=1), hidden**2, atol=1e-14)

    # How strong would that fourth-write change be without paired errors?
    def meters(u):
        return np.stack((3 * np.sin(u / 3), -2 * np.sin(u / 2)), axis=-1)

    single = np.sum((meters(w + control) - meters(w)) ** 2, axis=(1, 2)) / 6
    means = chart.waveform(chart.library(common), common, 24)
    late, prior = chart.scores(np.array(trials), means)
    return dict(
        receipt=packet.digest(runs.BOOK),
        basis=ids,
        rank=len(basis),
        smallest_nonzero=float(s[len(basis) - 1]),
        null_value=float(s[-1]),
        force3_outside=float(
            np.max(abs(force(z) @ (np.eye(len(common)) - projection)))
        ),
        angle_max=float(np.max(abs(3 * np.arcsin(d / 6)))),
        residual_max=float(max(amplitude)),
        dot_max=float(max(abs(overlap))),
        operator_difference=float(np.max(abs(common - fit))),
        contrast_control_min=float(np.min(np.linalg.norm(control, axis=1))),
        known_single_mean_nats=float(single.mean()),
        independent_late_vs_prior=float(sum(late - prior)),
        max_positive=float(np.max(overlap)),
        dot=overlap.tolist(),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
