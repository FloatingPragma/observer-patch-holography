"""First-report hand probabilities given only one of the proposed surface charts."""

import numpy as np

from ...chime import ports, sphere
from ...unison_weave import law as weave
from . import surface


def settings(graph, homes):
    """Offer the reader all placements of the instrument. No meter key enters."""
    faces = sphere.sphere(2)
    labels = {tuple(sorted(face)):k for k, face in enumerate(faces)}
    pairs = sorted({tuple(sorted((x, y))) for f in faces for x, y in zip(f, np.roll(f, 1))})
    inventory = np.zeros_like(graph.signs)
    for k, (x, y) in enumerate(pairs):
        inventory[x, k], inventory[y, k] = 1, -1
    maps = graph.maps(surface.Surface(inventory))
    endpoints = np.array(list(graph.contact))[np.argsort(list(graph.contact.values()))]
    triangles = []
    for row in homes:
        corners = np.unique(endpoints[row != 0])
        if len(corners) != 3:
            raise ValueError('incomplete station')
        triangles.append(corners)
    origins = np.array([[labels[tuple(sorted(face))] for face in chart[triangles]] for chart in maps])
    tone = weave.colours(2)[maps]
    x, y = endpoints.T
    types = weave.FACE[(tone[:, x] ^ tone[:, y])-1]
    patterns, choice = np.unique(types, axis=0, return_inverse=True)
    return maps, origins, patterns, choice.ravel()


def routes(homes, slots, swaps, pulses, mask):
    """Walk backward from each read. A crossing repeats the incoming contact pulse."""
    trial, detector = np.nonzero(mask)
    order = np.argsort(detector, kind='stable')
    trial, detector = trial[order], detector[order]
    # The two homes on a contact use opposite signs of its opening difference.
    incidence = np.where(homes.T != 0)[1].reshape(-1, 2)
    if np.any(homes.sum(axis=0)) or np.any(np.count_nonzero(homes, axis=0) != 2):
        raise ValueError('inconsistent endpoints')
    other = incidence.sum(axis=1)
    here, slot = detector.copy(), np.full(len(detector), 2)
    records = []
    while np.any(slot >= 0):
        use = np.flatnonzero(slot >= 0)
        t, h = trial[use], here[use]
        k = slots[t, h, slot[use]]
        side = homes[h, k]
        if np.any(side == 0):
            raise ValueError('unknown local contact')
        crossing = swaps[t, k]
        angle = pulses[t, k]*side*np.where(crossing, -2, 1)/(2*np.sqrt(3))
        records.append((use, k, np.expm1(1j*angle)[:, None, None]))
        src = np.where(crossing, other[k]-h, h)
        where = slots[t, src] == k[:, None]
        if not np.all(where.sum(axis=1) == 1) or len(records) > homes.shape[1]:
            raise ValueError('inconsistent local order')
        here[use], slot[use] = src, where.argmax(axis=1)-1
    return trial, detector, records


def regressors(pattern, paths):
    trial, _, steps = paths
    test = np.tile(weave.TEST.conj(), (len(trial), 1, 1))
    for use, k, phase in steps:
        port = pattern[k]
        unitary = np.eye(5)+phase*ports.P[port]+phase.conj()*ports.Q[port]
        test[use] = test[use]@unitary
    axis = ports.N[1]
    fixed = np.zeros(5, complex)
    fixed[:3] = axis*(axis@weave.PLUS[:3])
    pair = weave.PLUS.copy()
    pair[:3] = 0.
    a = test@fixed
    b = test@(weave.PLUS-fixed-pair)
    c = test@pair
    constant = abs(a)**2+abs(b)**2+abs(c)**2
    terms = [2*b*a.conj(), 2*c*a.conj(), 2*b*c.conj()]
    return np.stack([constant, *(s for v in terms for s in (v.real, v.imag))], axis=-1)


def features(alpha, beta):
    return np.array([1., *(x for t in (alpha, beta, alpha-beta) for x in (np.cos(t), np.sin(t)))])


def sums(homes, patterns, data):
    """A squared error form per placement, home and possible analyzer, for both laws."""
    answers = data['answers']
    mask = answers[:, 0] != 0
    np.testing.assert_array_equal(mask, answers[:, 1] != 0)
    paths = routes(homes, data['slots'], data['swaps'], data['pulses'], mask)
    trial, detector, _ = paths
    seen, offsets = np.unique(detector, return_index=True)
    observations = (answers[trial, :, detector] > 0).astype(float)
    result = np.zeros((len(patterns), len(homes), 2, 9, 9))
    for j, pattern in enumerate(patterns):
        v = regressors(pattern, paths)
        y = np.broadcast_to(observations[:, None, :], (len(detector), 2, 2))
        a = np.concatenate((v, -y), axis=2)
        result[j, seen] = np.add.reduceat(a[:, :, :, None]*a[:, :, None, :], offsets, axis=0)
    return result, len(trial), len(paths[2])
