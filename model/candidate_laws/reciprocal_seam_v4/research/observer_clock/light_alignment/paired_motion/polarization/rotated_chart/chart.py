"""Centre the proper dihedral group of the measured star at each complete booking."""

from collections import Counter

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from .. import transport

X = np.array([[1, 0, 0], [0, 0, -1], [0, 1, 0]])
Y = np.diag([-1, 1, -1])
GROUP = np.array([a @ np.linalg.matrix_power(X, k)
                  for a in (np.eye(3, dtype=int), Y) for k in range(4)])


def actions(ports):
    d = ports.directions
    delta = (GROUP @ d.T).transpose(0, 2, 1)
    dist = np.linalg.norm(delta[:, :, None, :]-d[None, None, :, :], axis=3)
    perm = np.argmin(dist, axis=2)
    if dist.min(axis=2).max() > 1e-12 or not np.all(ports.weights[perm] == ports.weights):
        raise ValueError("The calibrated label or price changes under a turn")
    for row in perm:
        np.testing.assert_array_equal(np.sort(row), np.arange(len(d)))
    return perm


def component(ports, centre, perm):
    n = len(ports.reports)
    found = {centre: np.full(len(perm), centre, int)}
    pending = [centre]
    retain = {}
    while pending:
        i = pending.pop()
        image = ports.targets[found[i][:, None], perm]
        valid = np.all(image < n, axis=0)
        retain[i] = valid
        for images in image[:, valid].T:
            j = int(images[0])
            if j in found:
                if not np.array_equal(images, found[j]):
                    raise ValueError("Two paths give different images")
            else:
                found[j] = images.copy()
                pending.append(j)
    indices = sorted(found)
    return (np.array(indices), np.stack([found[i] for i in indices]).T,
            np.stack([retain[i] for i in indices]))


def restrict(ports, centre, perm):
    indices, images, admit = component(ports, centre, perm)
    n = len(indices)
    renamed = np.searchsorted(indices, images)
    np.testing.assert_array_equal(indices[renamed], images)
    targets = np.tile(np.r_[n:2*n, :n][:, None], (1, len(ports.weights)))
    i, d = np.nonzero(admit)
    labels = ports.targets[indices[i], d]
    j = np.searchsorted(indices, labels)
    np.testing.assert_array_equal(indices[j], labels)
    targets[i, d] = j
    targets[j+n, d] = i+n
    pos = ports.positions[indices]-ports.positions[centre]
    for g, row, moves in zip(GROUP, renamed, perm, strict=True):
        np.testing.assert_array_equal(np.sort(row), np.arange(n))
        np.testing.assert_allclose(pos @ g.T, pos[row], atol=1e-10, rtol=0)
        both = np.r_[row, n+row]
        np.testing.assert_array_equal(both[targets], targets[both[:, None], moves])
    for k in range(len(ports.weights)):
        np.testing.assert_array_equal(targets[targets[:, k], -1-k], np.arange(2*n))
    graph = coo_matrix((np.ones(targets.size),
                        (np.repeat(np.arange(2*n), targets.shape[1]), targets.ravel())),
                       shape=(2*n, 2*n))
    if connected_components(graph, directed=False, return_labels=False) != 1:
        raise ValueError("The copy ports are disconnected")
    return transport.Ports(ports.reports[indices], pos, ports.directions, ports.weights, targets), renamed


def census(ports):
    n = len(ports.reports)
    centres = np.flatnonzero((ports.targets[:n] < n).all(axis=1))
    perm = actions(ports)
    results = {}
    for i in centres:
        indices, _, keep = component(ports, int(i), perm)
        results[int(i)] = (len(indices), int(keep.sum()//2))
    peak = max(size for size, pairs in results.values())
    centre = min((i for i in results if results[i][0] == peak), key=ports.reports.__getitem__)
    part, renamed = restrict(ports, centre, perm)
    # A finite set's mean must be fixed by every symmetry of the set.
    # Both perpendicular axes fix just the central point in common.
    mean = ports.positions.mean(axis=0)
    distance = np.linalg.norm(ports.positions[centres]-mean, axis=1)
    observed = dict(centre=int(ports.reports[centre]), stars=len(results),
                    sizes=sorted(Counter(x[0] for x in results.values()).items()),
                    centres_at_peak=sum(x[0] == peak for x in results.values()),
                    min_distance=distance.min(), selected=part.census())
    return part, renamed, observed
