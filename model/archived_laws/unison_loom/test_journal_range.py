"""Active ancestry is checked against the actual commitment chains and graph."""
import json

import numpy as np
import pytest
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path

from . import journal_range as jr


def test_active_window_and_local_origins():
    result = jr.run()
    assert result == json.loads((jr.HERE/"journal_range.json").read_bytes())
    clocks = json.loads((jr.HERE/"tick.json").read_bytes())["local"]
    for key, row in result.items():
        info, _, _, _ = jr.receive(jr.HERE/"records"/key)
        links = np.array(info["neighbors"])
        n, writes = len(links), info["passes"]
        graph = csr_matrix((np.ones(3*n), links.ravel(), np.arange(0, 3*n+1, 3)),
                           shape=(n, n))
        h = shortest_path(graph, directed=True, unweighted=True, indices=0).astype(int)
        assert row["outward"] == [k if k < writes else None for k in h]
        assert row["round_trip"] == [2*k if 2*k < writes else None for k in h]
        assert row["tick_writes"] == clocks[key]["tick_writes"]
        assert row["rate_ticks"] == [
            sum(1 < t <= 1+k for t in clocks[key]["tick_writes"]) if k is not None else None
            for k in row["round_trip"]]
        assert row["local_round_trip"] == [[0, 2, 2, 2], [2, 0, 4, 4],
                                            [2, 4, 0, 4], [2, 4, 4, 0]]
    assert result["L1-7092"]["completed"] == 9
    assert result["L2-9093"]["completed"] == 315
    assert result["L2-6093"]["rate_ticks"][1:].count(0) == 17


def test_endpoint_inclusion_and_no_delivery_extension():
    info, _, _, _ = jr.receive(jr.HERE/"records"/"L1-7092")
    links = info["neighbors"]
    peer = links[0][0]
    assert jr.ancestry(links, 6, start=4)[1][peer] == 2
    out, returns = jr.ancestry(links, 6, start=5)
    assert out[peer] == 1 and returns[peer] is None
    assert jr.ancestry(links, 6, start=6)[0][peer] is None
    with pytest.raises(ValueError, match="active"):
        jr.ancestry(links, 6, start=0)


def test_changed_commitment_cannot_support_early_return():
    info, tape, signs, receipt = jr.receive(jr.HERE/"records"/"L1-7092")
    digest = receipt[0]["active_sha256"]
    chain = jr.active_chain(info, tape, signs, digest)
    outbound, inbound = jr.ancestry(info["neighbors"], info["passes"])
    jr.control(*chain, outbound, inbound)
    i = inbound.index(4)
    inbound[i] -= 1
    with pytest.raises(ValueError, match="return ancestry"):
        jr.control(*chain, outbound, inbound)
    tape["rate"][0, 0, 0] += 1
    with pytest.raises(ValueError, match="unmatched"):
        jr.active_chain(info, tape, signs, digest)


def test_best_uniform_euclidean_star_error():
    # All three radii at their allowed maximum. A regular triangle attains
    # the bound on the sum of the three squared pair distances.
    eps = (2-np.sqrt(3))/(2+np.sqrt(3))
    angles = 2*np.pi*np.arange(3)/3
    points = np.column_stack([np.cos(angles), np.sin(angles)])*(1+eps)
    np.testing.assert_allclose(np.linalg.norm(points-np.roll(points, 1, axis=0), axis=1),
                               2*(1-eps), atol=1e-14)
