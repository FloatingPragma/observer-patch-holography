"""Independent readout of held records, sign and angular loss."""

import numpy as np
import pytest
from .hand import anonymous, N, M, RADIUS
from .transfer import HERE, read


def test_deposited_hand():
    r = read(HERE / "hand.json")
    d = np.array(r["counts"])
    A, result = anonymous(d)
    S = abs(A) > 0
    np.fill_diagonal(S, False)
    assert S.sum() == 60
    # By graph distance, without using the inverse's spectral projectors.
    import scipy.sparse.csgraph as graph

    dist = graph.shortest_path(S, unweighted=True).astype(int)
    G = np.array([1, 1 / np.sqrt(5), -1 / np.sqrt(5), -1])[dist]
    assert np.max(abs(G - result["gram"])) < 1e-12
    assert np.isclose(np.linalg.svd(G, compute_uv=False)[2], 4)
    q, V = np.linalg.eigh(A)
    for k, row in r["held"].items():
        prob = abs((V * np.exp(-1j * q * int(k) * np.pi / 6)) @ V.T) ** 2
        assert np.max(abs(prob - np.array(row["raw"]) / N)) < RADIUS
    # Swapping the quadratures corresponds to the reversed sign.
    with pytest.raises(ValueError):
        anonymous(d[:, [0, 1, 3, 2]])
    # A detector that drops a possible outcome cannot certify the fit.
    with pytest.raises((AssertionError, ValueError)):
        anonymous(d[:, :, : M - 1])
