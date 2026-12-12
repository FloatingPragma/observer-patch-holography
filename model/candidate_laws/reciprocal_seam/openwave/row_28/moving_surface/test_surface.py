"""Replay, independent dynamics, rank controls and orientation controls."""

from fractions import Fraction as Q
import json

import numpy as np
from scipy import sparse

from model.candidate_laws.reciprocal_seam.openwave.row_28.moving_surface import (
    read as m,
)

SAVED = json.loads((m.HERE / "record.json").read_text())


def test_replay():
    assert SAVED == json.loads(json.dumps(m.record()))


def test_independent_first_order_seam_dynamics():
    _, cols, counts, depth, src, _, _, _ = m.geometry()
    ids = {e: i for i, e in enumerate(sorted(set().union(*cols)))}
    i, j, v = zip(
        *((ids[e], j, k) for j, c in enumerate(cols) for e, k in c.items()), strict=True
    )
    curl = sparse.csr_matrix((v, (i, j)), shape=(len(ids), len(cols)), dtype=float)
    electric = curl[:, src].toarray()
    magnetic = np.zeros((len(cols), len(src)))
    areas = np.array(counts)[:, None] / 6
    for t, panel in enumerate(SAVED["sums"]):
        signal = curl.T @ electric
        for i, row in panel.items():
            assert t + depth[int(i)] <= 23
            np.testing.assert_allclose(
                signal[int(i)], list(map(float, map(Q, row))), rtol=0, atol=1e-11
            )
        if t < 12:
            sample = SAVED["first_responses"][t]
            rows = sample["indices"]
            np.testing.assert_allclose(
                signal[rows],
                [[float(Q(x)) for x in line] for line in sample["rows"]],
                rtol=1.0e-12,
                atol=0,
            )
        magnetic -= signal / (3 * areas)
        electric += (curl @ magnetic) / 3


def test_equatorial_control_and_fold():
    # Four samples of a round equator under independent tilts.
    a, b, c, d = (1, 0, 0), (1, 1, 0), (1, 1, 1), (1, 1, -1)
    assert m.det(a, b, c) == m.det(b, a, d) > 0
    assert m.det(b, a, c) < 0
    # Octahedral sky. The graph Laplacian acts with one eigenvalue
    # on all three coordinate modes, so no cross residual occurs.
    xyz = np.vstack((np.eye(3, dtype=int), -np.eye(3, dtype=int)))
    adj = (xyz @ xyz.T == 0).astype(int)
    lap = 4 * xyz - adj @ xyz
    assert not np.any(np.cross(xyz, lap))
    assert m.margin(*[list(map(int, row)) for row in xyz[:3]]) > 0
    assert m.margin(*[(1, 0, 0)] * 3) == 0


def test_margin_and_jet_witnesses():
    def get(t, i):
        return [Q(x) for x in SAVED["sums"][max(t, 0)][str(i)]]

    for witness in SAVED["signs"]:
        a, b = [
            tuple(get(witness["t"], i) for i in tri) for tri in witness["triangles"]
        ]
        assert m.det(*a) * m.det(*b) < 0
        for tri in (a, b):
            assert np.linalg.svd(np.array(tri, float), compute_uv=False)[-1] > 3 / 1000
    for t, w in enumerate(SAVED["wedges"]):
        mat = []
        for i in m.CORE:
            y = np.array(get(t, i), dtype=float)
            s = np.array(get(t - 1, i), float) + np.array(get(t + 1, i), float)
            mat.append(np.cross(y, s))
        assert np.isclose(
            np.linalg.det(mat), float(Q(w["determinant"])), rtol=1.0e-9, atol=0
        )
        assert Q(w["epsilon"]) >= Q(1, 10**5)
