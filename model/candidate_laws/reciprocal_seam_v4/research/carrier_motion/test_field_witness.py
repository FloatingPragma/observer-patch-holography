"""All placements can be forged on the exterior panels through write three."""

import json
from itertools import permutations

from . import field_witness as w
from .test_motion import same, saved


def test_check():
    r = w.make()
    same(json.loads(json.dumps(r)), saved("field_witness"))
    assert r["controls"][-1]["identical_by_write"] == [20] * 4
    assert r["controls"][0]["identical_by_write"][-1] == 1
    assert r["controls"][-1]["active_faces"] == 94


def test_every_impostor():
    rows = saved("field_witness")["checks"]["all"]
    for x, y in permutations(rows, 2):
        i, j = ["ABCDE".index(c) for c in x["claim"]]
        a = y["matched_port_sums"]
        assert (a[i], a[j]) != (0, -3)
