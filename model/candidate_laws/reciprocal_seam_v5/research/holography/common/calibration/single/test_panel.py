"""Cross-check the schedule ambiguity with explicit v5 sector steps."""

import json

import numpy as np
from scipy.linalg import expm

from ...... import dynamics
from . import panel as p


def test_audit():
    assert p.report() == json.loads((p.HERE / "result.json").read_bytes())


def propagate(homes, edges, word, sender, charge):
    links = [(homes.index(i), homes.index(j)) for _, i, j in edges]
    fields = [word[k] for k, _, _ in edges]
    labels = [1] * len(homes)
    labels[homes.index(sender)] = tag = 5 if charge else 2
    [((after, z, _), prob)] = dynamics.primary(labels, links, fields).items()
    assert prob == 1 and list(after) == labels and list(z) == fields
    s = dynamics.Sector(links, dict(enumerate(after)), z)
    i = homes.index(sender)
    j = homes.index(1114)
    dest = next(k for k, w in enumerate(s.words) if w[j] == tag)
    U = [expm(-1j * s._generator(layer)) for layer in s.layers]
    state = np.eye(len(homes), dtype=complex)[0]
    h = []
    transfer = []
    assert len(U) == 5 and s.words[0][i] == tag
    for _ in range(16):
        for M, layer in zip(U, s.layers, strict=True):
            state = M @ state
            if any(j in links[k] for k in layer):
                transfer.append(abs(state[dest]) ** 2)
        h.append(abs(state[0]) ** 2)
    return np.array(h), transfer[0]


def test_schedule():
    homes, edges, fields, _, _ = p.load()
    alt = [edges[1], edges[0], *edges[2:]]
    assert p.period(edges) == p.period(alt) == 5
    for charge in (0, 4):
        for f in [fields[0], fields[340], fields[-1]]:
            x, d = propagate(homes, edges, f, 1112, charge)
            y, e = propagate(homes, alt, f, 1112, charge)
            assert np.max(abs(x - y)) < 1e-12
            assert d > 0.23 and e < 1e-25
            if not charge:
                assert abs(d - 0.25) < 1e-12
    assert p.local_colour(edges, 1104, 128) == p.local_colour(edges, 1105, 128)


def test_early():
    homes, edges, fields, _, _ = p.load()
    x, _ = propagate(homes, edges, fields[420], 1104, 4)
    y, _ = propagate(homes, edges, fields[223], 1104, 4)
    assert np.max(abs(x[:6] - y[:6])) < 1e-12
    assert 1.044e-7 < abs(x[6] - y[6]) < 1.045e-7
