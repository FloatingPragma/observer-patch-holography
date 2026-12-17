"""World release launch tags test conservation without a stationary input."""

import json
from pathlib import Path

import numpy as np

from . import sweep as s


def test_partition_by_unvisited_cuts():
    g = s.u.profile.source.guide(False)
    for companion in (4, 5):
        cuts = g.data[3][g.data[0][:, 9] == companion, :9]
        for k, layer in enumerate(s.LAYERS, 1):
            ix, edges = s.channels(cuts, k)
            missing = np.setdiff1d(np.arange(252), ix)
            other = np.delete(cuts, layer, axis=1)
            # One omitted indicator for each block, including one-slot blocks.
            assert set(map(tuple, other[missing])) == set(map(tuple, other))
            assert len(missing) == len(np.unique(other, axis=0))
            assert set(edges).isdisjoint(layer)
            assert set(edges).union(layer) == set(range(8))


def test_free_comparison():
    data = s.report()
    path = Path(s.__file__)
    previous = json.loads(path.with_suffix(".json").read_bytes())
    reference = json.loads(path.with_name("uniform.json").read_bytes())
    for field in ("homes", "unit", "manifest"):
        assert reference[field] == data[field] == previous[field]
    assert data["rank_unit"] == previous["rank_unit"]
    extra = {}
    for arm, sign in (("N", [1, 1, 1, -1, -1]), ("P", [1] * 5)):
        a, b = data[arm], previous[arm]
        for name, size, threshold in (
            ("four_offsets", [756, 684], 7e-4),
            ("with_closure", [1008, 761], 6e-7),
        ):
            assert a[name]["shape"] == b[name]["shape"] == size
            for key in ("minimum_singular", "lower_bound"):
                assert abs(a[name][key] - b[name][key]) < 10
            assert a[name]["lower_bound"] / data["rank_unit"] > threshold
            assert size[0] - 252 < size[1]
        np.testing.assert_allclose(a["mean_prices"], b["mean_prices"], rtol=0, atol=2)
        assert abs(a["mixed"] - reference[arm]["action"][2]) < 2
        assert abs(a["mixed"] - b["mixed"]) < 2
        w = a["witness"]
        assert (
            w["charges_in_thirds"]
            == b["witness"]["charges_in_thirds"]
            == [1, 1, 0, 1, 1, 1, -3 if arm == "N" else 0, 1, -3]
        )
        np.testing.assert_allclose(
            w["first_two"], b["witness"]["first_two"], atol=2, rtol=0
        )
        assert (w["first_two"][0] - w["first_two"][1]) / data["unit"] > 1.70
        for start in s.OFFSETS:
            row = a["held"][str(start)]
            for key in ("shells", "price"):
                np.testing.assert_allclose(
                    row[key], b["held"][str(start)][key], atol=2, rtol=0
                )
            assert min(np.array(row["shells"]) * sign) / data["unit"] > 0.006
            extra[arm, start] = (row["price"] - a["mixed"]) / data["unit"]
    assert extra["N", 28] - extra["P", 28] > 0.011
    assert extra["N", 56] - extra["P", 56] < -0.0059
