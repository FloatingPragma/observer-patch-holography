"""Profile clock rules on observed terminal tags. No unobserved trajectory enters."""

from math import log, pi
import numpy as np
from scipy.special import logsumexp

from . import free_stop
from ... import candidate as law


def cases(records):
    """P(observed label)=a+Re(b exp(-i angle)), retaining both settings."""
    columns = []
    counts = []
    for q, sign, cells in records:
        k, w, setting, tag, number = np.asarray(cells).T
        exits = np.bincount(setting, weights=number, minlength=5).astype(int)
        good = setting < 2
        counts.append([q, sign, *exits.tolist(), int(k @ number), int(w @ number)])
        k, w, setting, tag, number = [v[good] for v in (k, w, setting, tag, number)]
        # Tag 0 and 3 have equal likelihood under every lower-clock rule.
        # Their common factor of one half cancels from all scores.
        tag[tag == 3] = 0
        p = np.exp((np.arange(2) - q) / 16)
        logs = k[:, None] * np.log(p) + w[:, None] * np.log1p(-p)
        start = law.pulse(5, -sign * pi / 6)[:3, 0]
        waves = np.stack([law.pulse(0, t * pi / 6)[:3, :3] for t in (-1, 1)])[
            setting, tag, :
        ]
        pop = np.array([abs(start[0]) ** 2, np.sum(abs(start[1:]) ** 2)])
        scale = np.exp((logs - logsumexp(logs + np.log(pop), axis=1)[:, None]) / 2)
        a = waves[:, 0] * start[0] * scale[:, 0]
        b = (waves[:, 1:] @ start[1:]) * scale[:, 1]
        columns.append(
            (k, w, number, abs(a) ** 2 + abs(b) ** 2, 2 * np.conjugate(a) * b)
        )
    return np.column_stack(counts).T.tolist(), tuple(
        map(np.concatenate, zip(*columns, strict=True))
    )


def search(data, questions):
    """Numerical enclosure over a period using concavity and bounded curvature."""
    k, w, c, a, b = data
    n = k + w if questions else k
    ref = a + (b * np.exp(-1j * k / 16)).real
    assert ref.min() > 0

    def score(x):
        p = a + (b * np.exp(-1j * n * x)).real
        return float(c @ np.log(p / ref))

    # Use a tangent to log at the central probability enlarged by the
    # Taylor remainder. Sum the slopes before maximizing over the cell.
    def block(grid, h):
        z = b[:, None] * np.exp(-1j * n[:, None] * grid)
        p = a[:, None] + z.real
        assert p.min() > 1e-15
        bigger = p + (abs(b) * n * n * h * h / 2)[:, None]
        loss = c @ np.log(p / ref[:, None])
        upper = c @ np.log(bigger / ref[:, None]) + h * abs((c * n) @ (z.imag / bigger))
        return loss, upper

    def bounds(grid, h):
        return np.concatenate(
            [np.array(block(grid[j : j + 48], h)) for j in range(0, len(grid), 48)],
            axis=1,
        )

    threshold = -log(100)
    best = -np.inf
    centre = None
    excluded = -np.inf
    grid = np.array([0.0])
    h = pi
    for _ in range(22):
        h /= 2
        grid = np.sort(np.r_[grid - h, grid + h])
        loss, upper = bounds(grid, h)
        j = int(np.argmax(loss))
        if loss[j] > best:
            best = float(loss[j])
            centre = float(grid[j])
        # Keep both candidates for the supremum and the entire likelihood set.
        active = upper >= min(best, threshold) - 1e-6
        if not active.all():
            excluded = max(excluded, float(np.max(upper[~active])))
        if h < 1e-5:
            break
        grid = grid[active]
    good = grid[upper >= threshold - 1e-6]
    bands = [
        [float(x.min() - h), float(x.max() + h)]
        for x in np.split(good, 1 + np.flatnonzero(np.diff(good) > 3 * h))
        if len(x)
    ]
    # Only the maximizing cells need further refinement.
    keep = upper >= best - 1e-6
    grid = grid[keep]
    for _ in range(10):
        h /= 2
        grid = np.r_[grid - h, grid + h]
        loss, upper = bounds(grid, h)
        j = int(np.argmax(loss))
        if loss[j] > best:
            best = float(loss[j])
            centre = float(grid[j])
        grid = grid[upper >= best - 1e-6]
    cap = max(best, float(upper.max()), excluded)
    assert cap - best < 1e-4
    return dict(
        best=centre,
        gain=-best,
        lower=-cap,
        bands=bands,
        disabled=-score(0),
        fixed=-score(1 / 16),
    )


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    rows = free_stop.read()
    result = {}
    for key, sample in (("pooled", rows), ("floor", rows[:2]), ("high", rows[2:])):
        counts, data = cases(sample)
        result[key] = dict(
            counts=counts, question=search(data, True), ready=search(data, False)
        )
    return result


if __name__ == "__main__":
    import json

    print(json.dumps(verify(), indent=1))
