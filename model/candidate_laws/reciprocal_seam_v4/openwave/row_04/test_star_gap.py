"""Independent single-contact law and sharp counterexamples to shorter logs."""

import json
from math import hypot, pi, sin

import numpy as np
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import expm_multiply

from . import star_gap as a


def test_star_gap():
    data = json.loads(a.OUT.read_text())
    assert json.loads(json.dumps(a.read())) == data
    assert data["minimum_link_sets"] == [[0, 1, 5], [0, 2, 5]]

    def transfer(d):
        h = hypot(pi / 4, d / 216)
        return (pi / 4 * sin(h) / h) ** 2

    expected = (1 - transfer(1)) ** 2 * transfer(8) * transfer(9)
    assert abs(data["isolation_and_connected_split"][-1][1] - expected) < 1e-12

    _, _, s = a.q.source()
    v = a.q.instrument(s)[0]
    for layer in s.layers[:3]:
        h = diags(s.electric + len(layer) * pi / 4)
        for k in layer:
            h -= csr_matrix(
                (np.full(len(v), pi / 4), (np.arange(len(v)), s.swaps[k])),
                shape=h.shape,
            )
        v = expm_multiply(-1j * h, v)
    # Read terminal fluxes only. Each false positive differs in one
    # of three disjoint sets, hence every pair of reports can fail.
    target = np.array([0, 0, 3, -1, -1, 3, 0])
    fields = np.array(s.fluxes)

    def rate(f):
        return np.sum(abs(v[(fields == f).all(axis=1)]) ** 2)

    assert abs(rate(target) - expected) < 1e-13
    assert rate(target + [1, 0, 0, 0, 0, 0, 0]) > 0.031
    assert rate(target + [0, -1, -1, 0, 0, 0, 0]) > 0.031
    assert rate(target + [0, 0, 0, 0, 0, -3, 0]) > 0.062
