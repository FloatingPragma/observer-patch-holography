from fractions import Fraction as F
from itertools import product
import json

from . import pooled


def test_intervals():
    result = pooled.read()
    assert result == json.loads((pooled.HERE / "pooled.json").read_bytes())
    r = F(result["minimum_ratio"])
    assert 111 < r < F(821236743, 7398400)
    err = F(result["per_entry_error"])
    src = json.loads((pooled.HERE / "records.json").read_bytes())["electric"]
    for m in src["normalized_matrices"][:3]:
        lo, _, h = pooled.det_interval(m, err)
        for offsets in product([-err, err], repeat=4):
            a, b, c, d = [F(x) + y for x, y in zip(sum(m, []), offsets, strict=True)]
            assert lo <= a * d - b * c <= h


def test_geometric_drift_and_shear():
    for gain in [F(3, 2), F(2, 5)]:
        for drift in [F(7), F(1, 19)]:
            for areas, ratio in [([1, 1, 1], 1), ([1, F(9, 8), 1], F(64, 81))]:
                x, y, z = [gain * drift**i * v for i, v in enumerate(areas)]
                assert x * z / y**2 == ratio
