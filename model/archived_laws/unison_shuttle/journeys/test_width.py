"""An independent calculation of the thickness bound and the same signal floor."""

from hashlib import sha256
import json

import numpy as np
import pytest
from scipy.linalg import eigvalsh

from . import moment, width
from .survey import HERE, SEEDS, load
from .test_moment import compare


def test_replay():
    saved = json.loads((HERE / "width.json").read_bytes())
    compare(width.run(), saved)
    assert saved["plan"] == sha256((HERE / "WIDTH_PLAN.md").read_bytes()).hexdigest()
    assert saved["speed"] == sha256((HERE / "speed.json").read_bytes()).hexdigest()


@pytest.mark.parametrize("seed", SEEDS)
def test_thickness(seed):
    data = json.loads((HERE / "width.json").read_bytes())
    motion = json.loads((HERE / "speed.json").read_bytes())["histories"][seed]
    reach = json.loads((HERE / "radial.json").read_bytes())["histories"][seed]
    assert reach["forced_groups"] == [reach["finite"]]
    bad = np.maximum(reach["outbound"], reach["inbound"]) >= 1280
    parent, q, _ = load(seed)
    basis, cov, y = moment.archived(seed)
    cov, y, u = cov[:3, :3], y[:, :3], basis[:, :3]
    for label, indices in zip(("all", "pair"), moment.split(q, parent), strict=True):
        rows = indices[~q[indices][:, bad].any(1)]
        row = data["histories"][seed][label]
        assert len(rows) == row["retained"] == motion[label]["used"]
        x = q[rows]
        signal = y[rows]
        t = np.linalg.svd(moment.centered(x @ u), full_matrices=False)[0]
        z = t.T @ signal
        small = np.sqrt(eigvalsh(z.T @ z, cov)[0])
        assert row["smallest"] == pytest.approx(small)
        a = x.T @ t
        r = np.linalg.norm(a, axis=1)
        weights = np.divide(
            a, np.sqrt(r[:, None]), out=np.zeros_like(a), where=(r[:, None] > 0)
        )
        bound = np.linalg.norm(weights, ord=2) * np.sqrt(r.sum())
        assert row["bound"] == pytest.approx(bound)
        margin = max(0, small - data["cutoff"])
        floor = 2 * margin * np.sqrt(eigvalsh(cov)[0]) / bound
        assert row["width"] == pytest.approx(floor)
        assert (row["width"] > 0) == (label == "all")
        assert floor <= np.ptp(u[x.any(axis=0)], axis=0).min()
        # Translation invariance and a flat-response negative control.
        result = width.width(x, u + 2, signal + 3, cov)
        assert result["width"] == pytest.approx(floor)
        signal[:, -1] = 4
        assert width.width(x, u, signal, cov)["width"] == 0
        m = motion[label]
        L = m["positive"] * m["lower_span"]
        B = m["se"] ** 2 / 3
        assert row["squared_signal"] == pytest.approx(L**2 / B)
        assert row["conditional_focus"] == pytest.approx(2 * L**2 / (3 * B))
