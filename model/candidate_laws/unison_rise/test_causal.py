"""Check counts against direct reachability and both actual receiver histories."""

import json
import numpy as np
import pytest
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path

from . import causal


def test_counts_against_explicit_transitive_closure():
    # A small cubic ladder. Relabel two homes at distance four as 0 and 15.
    adj = np.zeros((16, 16), dtype=np.int8)
    for i in range(16):
        adj[i, [i ^ 8, 8 * (i // 8) + (i + 1) % 8, 8 * (i // 8) + (i - 1) % 8]] = 1
    perm = np.arange(16)
    perm[[4, 15]] = [15, 4]
    adj = adj[perm][:, perm]
    rows = [np.flatnonzero(x).tolist() for x in adj]
    d = causal.distances(rows)
    np.testing.assert_array_equal(d, causal.distances(rows, flood=True))
    t = 14
    step = np.diag(np.ones(t), 1)
    matrix = np.kron(step, adj + np.eye(len(d)))

    def count():
        dist = shortest_path(csr_matrix(matrix), unweighted=True, directed=True)
        return int(np.count_nonzero(np.isfinite(dist))) - len(dist)

    base = count()
    assert base == causal.summary(d, t)["comparable"]
    links = [(0, 1, 15, 4), (15, 4, 0, 7), (0, 5, 15, 8), (15, 8, 0, 11)]
    for i, a, j, b in links:
        matrix[16 * a + i, 16 * b + j] = 1
    assert count() == base + sum(causal.extra_pairs(d, t, links))
    with pytest.raises(ValueError, match="requires"):
        causal.extra_pairs(d, t, [(0, 1, 15, 5)])


def test_nonreciprocal_headers_rejected():
    with pytest.raises(ValueError):
        causal.distances([[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 4], [1, 2, 3]])


def test_public_order():
    report = causal.run()
    assert report == json.loads(causal.OUTPUT.read_text())
    for row in report.values():
        assert row["dual_hops"] == 4
        a, b = (row["views"][key]["receipt"] for key in ("0", "15"))
        assert a["active_sha256"] == b["active_sha256"]
        if "matched_ordinary_receipts" in row:
            assert (
                a["active_sha256"]
                != row["matched_ordinary_receipts"]["home"]["active_sha256"]
            )
        assert (a["seal"] - row["passes"], b["seal"] - row["passes"]) == (48, 45)
        for k in ("prefix", "repairs_only"):
            s = row[k]
            assert s["comparable"] + s["incomparable"] == s["all_pairs"]
            assert s["service_barrier_comparable"] > s["comparable"]
        for c in row.get("controls", {}).get("comparisons", []):
            assert c["measured_difference"] == pytest.approx(41812.18929191, abs=1e-6)
    quiet, reach = report["panel"], report["reach"]
    assert quiet["distance_sha256"] == reach["distance_sha256"]
    assert not quiet["opening_to_hit"] and not quiet["detected_events"]
    assert reach["detected_events"][0] == [173, 176, 179]
    assert reach["detected_events"][-1] == [189, 192, 195]
    assert sum(reach["added_comparabilities"]) == 21499
    for signed, other in (("pair", quiet), ("duplex", reach)):
        row = report[signed]
        assert row["prefix"] == other["prefix"]
        assert row["allocation"] == other["allocation"]
        assert row["trigger_additions"] == 0
        assert len(row["signed_links"]) == len(row["passive_links"]) == 8
        assert sum(row["passive_added_comparabilities"]) > 0
        assert len(row["measured_signed_contrasts"]) == (8 if signed == "pair" else 0)
