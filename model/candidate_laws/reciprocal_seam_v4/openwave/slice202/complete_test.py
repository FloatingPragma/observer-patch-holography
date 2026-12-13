"""Check the named preparations and independently enclose all two-lag readings."""

from itertools import product
import json
import numpy as np

from model.candidate_laws.reciprocal_seam_v4.openwave.slice202 import (
    complete_clock as cc,
    long,
    long_test,
)
from model.candidate_laws.reciprocal_seam_v4.runner import check


def test_complete():
    data = cc.read(cc.HERE / "complete.json")
    check(data, json.loads((cc.HERE / "complete_clock.json").read_bytes()))
    assert len(data["panels"]) == 12
    examples = data["examples"]
    assert sum(row["booked"][0] == 3 for row in examples) == 25
    for j in (0, 16, 32):
        near = examples[j : j + 8]
        for x, y in zip(near, examples[:8], strict=True):
            assert x["owners"] == y["owners"] and x["panels"] == y["panels"]
    assert examples[0]["arrival"] == [[25, 2, 2], [26, 2, 0], [26, 2, 0]]
    assert examples[32]["arrival"] == [[25, 0, 2], [26, 0, 0], [26, 0, 0]]
    assert [examples[i]["arrival"] for i in (4, 20, 36)] == [
        [[532, 2, 0], [533, 2, 2], [531, 2, 0]],
        [[536, 2, 0], [537, 2, 2], [535, 2, 0]],
        [[536, 0, 0], [537, 0, 2], [535, 0, 0]],
    ]
    spheres = json.loads((cc.HERE / "complete.json").read_bytes())["spheres"]
    assert (
        len(
            {s["segments"][0]["cases"][1]["archived"]["source_sha256"] for s in spheres}
        )
        == 1
    )
    assert examples[40]["owners"] == [872415300, 872416008, 872415303]
    assert examples[40]["arrival"] == [[49121, 0, 0], [49120, 0, 2], [49122, 0, 0]]


def test_enclosed():
    assert 32 * cc.ENDS[-1] / long_test.K < 1.4e-12
    for c, initial, first, ref in product((-3, 0), (-3, 0), (True, False), (0, -1)):
        code = c, c - initial, first, ref
        p = long_test.propagate(*code, cc.ENDS[-1])
        t = long.history(*code, horizon=cc.ENDS[-1])
        np.testing.assert_allclose(
            t[2::2, 2], [x / long_test.K**2 for x in p], rtol=0, atol=2e-11
        )
        for bank in long.ranges(t, cc.ENDS):
            q = p[bank["first"] // 2 - 1 : bank["last"] // 2]
            d, e = long_test.covariance(q, 1), long_test.covariance(q, 4)
            assert d < -0.005 if c else d > 0.0117
            assert e < -0.012
            assert long.classification(d, e) == -c
            assert abs(d - bank["lag2"][2]) < 2e-11
            assert abs(e - bank["lag8"][2]) < 2e-11
            assert abs(bank["marked_lag2"][2]) < 0.000039
            assert abs(bank["marked_lag8"][2]) < 0.000001
            assert (
                long.classification(bank["marked_lag2"][2], bank["marked_lag8"][2])
                is None
            )
