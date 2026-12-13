import json
from math import atan2, pi

import numpy as np
import sympy as sp

from . import read as r


def test_record_and_ordinary_arm():
    result = r.record()
    assert result == json.loads((r.HERE / "record.json").read_bytes())
    for key in ("first", "second", "pooled"):
        row = result[key]
        assert not row["folds"] and row["containing"] == [[2, 3, 4]]
    assert result["bound"] < 2e-15
    assert [len(result[k]["folds"]) for k in ("raw", "erased")] == [15, 16]
    assert all(result[k]["least"] == 0 for k in ("raw", "erased"))


def test_independent_area_and_margin():
    # Rebuild from totals using floating point. No prior port directions.
    archive, _ = r.load()
    panel = archive.sum(axis=0)
    b = panel[:, [13, 7, 5], :]
    p = b[:, :, 2] / b[:, :, 0]
    x = (p[::2] - p[1::2]) * [1, -1, 1]
    n = int(np.min(4 / (1 / b[::2, :, 0] + 1 / b[1::2, :, 0])))
    assert n == 8198
    y = x[np.array(r.FACES)]
    assert int(n * np.linalg.svd(y, compute_uv=False).min() ** 2) == 108
    area = 0.0
    for triangle in y:
        a, b, c = triangle / np.linalg.norm(triangle, axis=1)[:, None]
        area += 2 * atan2(abs(np.linalg.det([a, b, c])), 1 + a @ b + b @ c + c @ a)
    assert abs(area - 4 * pi) < 1e-13


def test_common_calibration_and_broken_labels():
    archive, _ = r.load()
    x, n = r.sample(archive.sum(axis=0))
    w = sp.Matrix([[1, 0, 0], [1, -2, 0], [3, 5, 1]])
    v = sp.Matrix([r.RAY]) * w
    original = r.certificate(x, n)
    altered = r.certificate(x * w, n, tuple(v))
    assert altered["containing"] == original["containing"]
    assert altered["folds"] == []
    assert altered["orientations"] == [-z for z in original["orientations"]]
    x.row_swap(0, 1)
    assert r.certificate(x, n)["folds"]


def test_ray_multiplicity_is_necessary():
    # The weak icosahedron is consistently oriented yet gives seven sheets.
    from .. import read as ports

    v = ports.cell.oriented_cell_frames()[1].T
    # A rational approximation keeps the exact sign checks inexpensive.
    y = sp.Matrix(np.rint(np.asarray(v, float) * 10**6).astype(int))
    out = r.certificate(y, 1, (-8, -1, 2))
    assert out["folds"] == [] and len(out["containing"]) == 7
