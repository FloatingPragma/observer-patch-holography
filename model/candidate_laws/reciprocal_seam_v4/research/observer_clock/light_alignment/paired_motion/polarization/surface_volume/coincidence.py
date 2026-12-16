"""Which surface coincidences suffice to recover a distribution of reports?"""

from collections import deque
import json

import numpy as np

from ... import survey
from .. import motion, transport
from ..fixed_fork import fork, spatial
from . import reader

STOP = 23


def forest(ends):
    graph = [[] for _ in range(int(ends.max())+1)]
    for i, (a, b) in enumerate(ends):
        graph[a].append((b, i))
        graph[b].append((a, i))
    seen = set()
    tree = []
    remaining = np.ones(len(ends), bool)
    for root in range(len(graph)):
        if root in seen:
            continue
        queue = deque([root])
        seen.add(root)
        while queue:
            node = queue.popleft()
            for other, i in graph[node]:
                if other not in seen:
                    tree.append((other, node, i))
                    remaining[i] = False
                    seen.add(other)
                    queue.append(other)
    return tree[::-1], np.flatnonzero(remaining)


def marginals(ends, events):
    counts = np.zeros(int(ends.max())+1, dtype=events.dtype)
    for col in ends.T:
        np.add.at(counts, col, events)
    return counts


def reconstruct(ends, sums, extra):
    """Use only the two surface lists and the selected joint counts."""
    tree, saved = forest(ends)
    if len(extra) != len(saved):
        raise ValueError("Incomplete coincidence record")
    result = np.zeros(len(ends), dtype=sums.dtype)
    result[saved] = extra
    residual = sums-marginals(ends, result)
    for leaf, parent, edge in tree:
        result[edge] = residual[leaf]
        residual[parent] -= residual[leaf]
        residual[leaf] = 0
    if np.any(residual) or np.any(result < 0):
        raise ValueError("Incompatible endpoint and joint counts")
    return result


def launch(ports, reports):
    """Four positive-band packets with identical tag and copy at the named reports."""
    q = ports.operator()
    tree_size, gain = fork.capacity(ports.limit)
    m = spatial.bills(fork.Fork(tree_size, None), gain, 0.)[1]
    result = []
    for report in reports:
        v = ports.packet(report)
        _, y = motion.interpolate(q, v, ports.limit, [STOP], m, hold=STOP, nodes=1024)
        result.append(np.sum(abs(y.reshape(4, len(ports.reports)))**2, axis=0))
    probabilities = np.array(result).reshape(2, 2, -1).mean(axis=1)
    np.testing.assert_allclose(probabilities.sum(axis=1), 1., atol=1e-10, rtol=0)
    return probabilities


def run():
    data = survey.recover()
    first = transport.build(data, True)
    second = transport.build(data, False)
    for field in ("positions", "targets", "directions", "reports", "weights"):
        np.testing.assert_array_equal(getattr(first, field), getattr(second, field))
    ends = data.terminals
    cross = reader.rectangle(data, reader.addresses(data, True))
    indices = cross["indices"].reshape(2, 2)
    before = np.zeros((2, len(ends)), dtype=int)
    before[np.arange(2)[:, None], indices] = 1
    np.testing.assert_array_equal(*[marginals(ends, row) for row in before])
    table = launch(first, cross["reports"])
    _, saved = forest(ends)
    radius = np.sqrt(np.log(2*4*(len(ends)+len(data.labels))/.01)/(2*motion.COPIES))
    homes = {}
    for home in data.homes:
        rng = np.random.default_rng([2026120202, home, 19])
        shots = np.array([rng.multinomial(motion.COPIES, row/row.sum()) for row in table])
        totals = np.array([marginals(ends, row) for row in shots])
        for row, counts, aggregate in zip(table, shots, totals, strict=True):
            np.testing.assert_array_equal(reconstruct(ends, aggregate, counts[saved]), counts)
            if (np.max(abs(row-counts/motion.COPIES)) > radius
                    or np.max(abs(marginals(ends, row)-aggregate/motion.COPIES)) > radius):
                raise ValueError("Surface reader exceeds count allowance")
        tv, tolerance = [], []
        for side in ends.T:
            active = np.unique(side)
            tv.append(np.sum(abs(totals[0, active]-totals[1, active]))/(2*motion.COPIES))
            tolerance.append(len(active)*(radius+2e-8))
        homes[home] = dict(tv=tv, tolerance=tolerance, counts=shots.sum(axis=1))
    return dict(manifest=survey.screen_inputs.MANIFEST, extract=survey.screen_inputs.EXTRACT,
                contacts=survey.screen_patch.PIN, shots=motion.COPIES, start=cross,
                extra=len(saved), radius=radius, homes=homes)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
