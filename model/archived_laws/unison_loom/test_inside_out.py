import json

import numpy as np

from . import inside_out as io


def test_real_deliveries():
    result = io.run()
    assert result == json.loads((io.HERE/"inside_out.json").read_bytes())
    rows = result["deliveries"]
    assert len(rows) == 8
    forward = [r["forward"] for r in rows.values() if r["forward"]]
    assert len(forward) == 6
    assert sum(f["arrivals"] for f in forward) == 1376
    assert sum(f["receivers"] for f in forward) == 1434
    assert all(f["errors"] == 0 and f["reassigned_errors"] > 0 for f in forward)
    for mesh in result["levels"].values():
        w, h = mesh["witness"], mesh["held"]
        assert w["ids"][4] in mesh["star"]["sides"]["-"]
        assert w["ids"][5] not in w["ids"][:5] and len(set(w["ids"])) == 7
        assert w["D"]+w["C"] > w["G"] and 2*(w["A"]-w["B"]) > w["D"]-w["C"]+w["G"]
        assert 0 < h["tight"] < h["four"]["exact"] < h["pairs"]
        assert h["four"]["absolute_error"] < h["three"]["absolute_error"] < h["reassigned"]["absolute_error"]
        assert mesh["disjoint_maxima"] > 4


def test_all_homes_invert_and_preserve_identity():
    for key in ("L1-6092", "L2-7093"):
        info, tape, signs, receipts = io.receive(io.HERE/"records"/key)
        parents, _, _ = io.active_chain(info, tape, signs, receipts[0]["active_sha256"])
        d = io.counts(parents, info["passes"])
        n = len(d)
        for h, r in enumerate(io.atlas(d)["offsets"]):
            ids = io.panel(n, h, r)
            x = d[ids].T
            v = x[:, 1:]-x[:, :1]
            assert len(set(map(tuple, v))) == n
            y = x-x[h]
            assert np.array_equal(y.max(axis=1), d[h])
            assert np.array_equal(np.abs(y).max(axis=1), d[h])
            w = v-v[h]
            assert np.array_equal(d[h]-np.maximum(w.max(axis=1), 0), y[:, 0])
        i, j, _ = io.holdout(x, ids)
        assert not set(ids).intersection(i) and not set(ids).intersection(j)


def test_censoring_has_no_post_stop_extension():
    parents = np.array([[0,1], [1,0]])
    d = io.counts(parents, 0)
    assert d.tolist() == [[0,-1], [-1,0]]
    assert io.confirmed(d, [0,1], 0).tolist() == [-1,-1]
    assert io.confirmed(io.counts(parents, 1), [0,1], 0).tolist() == [2,1]
