"""Use the retained detector receipt and both words at every changed edge."""

import json
import numpy as np
import pytest
from . import choose, audit


@pytest.mark.parametrize("mode", ["alt", "next"])
def test_released_comparison(mode):
    here = choose.HERE
    later = mode == "next"
    read = json.loads((here / "audit.json").read_bytes())[mode]
    path = here / ("choice_next.json" if later else "choice.json")
    choice = json.loads(path.read_bytes())
    assert read["choice_sha256"] == choose.settle.digest(path)
    assert choice["plan"] == choose.settle.digest(
        here / ("NEXT_PLAN.md" if later else "PLAN.md")
    )
    assert choice["archive"] == choose.settle.digest(here / "ordinary.json")
    item = choice["selected"]
    assert item["detector"] == (163 if later else 1)
    assert [r["seal"] for r in read["seals"]] == ([148, 102] if later else [147, 193])
    for i, name in enumerate(("ordinary", mode)):
        case = next(
            iter(json.loads((here / (name + ".json")).read_bytes())["cases"].values())
        )
        assert read["seals"][i]["active_sha256"] == case["seals"][0]["active_sha256"]
        if i:
            assert case["swaps"] == item["swaps"]
    assert read["same_initial_calibration"] == later
    assert len(set(read["first_offer_hashes"])) == (1 if later else 2)
    assert read["next_gain_difference"] == 5
    pairs = np.array([v[:2] for v in read["changed"]])
    gain = np.array([v[2] for v in read["changed"]])
    assert audit.route(item, pairs, gain) == read["changed"]
    with pytest.raises(AssertionError):
        audit.route(item, pairs, -gain)
    data = {v[0]: v[1:] for v in read["receipts"]}
    ring = item["ring"]
    assert item["detector"] == min(j for i in ring for j in data[i][0] if j not in ring)
    for site, (lab, a, b) in data.items():
        assert a[0] // 27 == b[0] // 27 and a[-1] // 3 % 3 == b[-1] // 3 % 3
        for w in a, b:
            assert [c // 27 for c in w[1:]] == [c // 3 % 3 for c in w[:-1]]
    for k, key in ((1, "route"), (2, "other")):
        r = item[key]
        for i, j in zip(r, r[1:]):
            assert data[i][k][data[i][0].index(j)] == 12
            assert data[j][k][data[j][0].index(i)] == 28
        for i, j, h in zip(r, r[1:], r[2:]):
            a = data[j][0].index(i)
            b = data[j][0].index(h)
            assert a < b and all(w == 10 for w in data[j][k][a + 1 : b])
    _, x, y = data[item["detector"]]
    assert (x != y) == later
