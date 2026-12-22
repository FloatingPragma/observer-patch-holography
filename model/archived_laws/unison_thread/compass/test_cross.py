import json
import numpy as np
import pytest
from . import cross, archive
from .test_compass import _compare


def test_replay_and_scope():
    r = cross.report()
    _compare(r, json.loads((archive.HERE / "cross.json").read_bytes()))
    a, b = r["starts"].values()
    assert a["cost_lower"] < 0 < b["cost_lower"]
    assert abs(b["direct"]) < b["unit_sd"]
    assert a["n"] == 111 and b["n"] == 3630


@pytest.mark.parametrize("name", cross.PANELS)
def test_mixed_moment(name):
    with np.load(cross.ROOT / (name + ".npz")) as src:
        x, y, z = (src[k] for k in ("vacancy", "doubles", "meters"))
    w, info = cross.weights(x, y)
    assert info["nuisance_rank"] == 27
    a = np.array([[1.0, 3, 2], [0, 1, 1], [1, -2, 4]])
    b = np.array([[1.0, 2, -1], [2, 3, 4], [2, 0, 1]])
    u, v = x @ a + [19, 4, 0], y @ b + [-12, 3, 6]
    response = 2 * info["alpha"] * np.sum(a * b)
    for field, expected in ((u, 0), (v, 0), (u + v, response), (u - v, -response)):
        assert w @ np.sum(field**2, axis=1) == pytest.approx(expected, abs=1e-8)
    # Fitting after an offset, an orthogonal change of basis and a common
    # rotation of detector coordinates preserves the matrix product.
    h = np.array([[0.0, 1, 0], [0, 0, -1], [1, 0, 0]])
    fit = cross.estimate(x @ h, y @ h, z @ h + 41)
    ref = cross.estimate(x, y, z)
    for k in ("product", "cost_lower", "direct", "unit_sd"):
        assert fit[k] == pytest.approx(ref[k], abs=1e-9)
    # No mixed term is identifiable if the populations are locked together.
    with pytest.raises(ValueError):
        cross.weights(x, x)
