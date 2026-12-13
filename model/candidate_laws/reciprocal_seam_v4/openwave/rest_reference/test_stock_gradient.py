"""Independent two-word formula, exposed directions and parity determinant."""

import json
from pathlib import Path
import numpy as np
from ...runner import check
from . import stock_gradient as t

DATA = json.loads(Path(t.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(t.read(), DATA)
    assert len(DATA["panels"]) == 12 and DATA["common_price"] is None
    eps = 1e-4
    g = np.pi / 4
    assert 2 * g * eps / (0.5 - eps) < 0.000315
    for panel in DATA["panels"].values():
        rows = []
        for visit in panel["visits"]:
            j = visit["leaf"]
            rows.append(np.eye(3)[j] - np.eye(3)[0])
            for name, rec in visit["controls"].items():
                delta = (0.5 if j == 1 else -0.5) if name == "signed" else 0
                w = np.hypot(g, delta / 2)
                transfer = (g * np.sin(w) / w) ** 2
                assert abs(transfer - rec["transfer"]) < 1e-13
                assert abs(0.5 - delta * transfer / (2 * g) - rec["odd"]) < 1e-13
                assert abs(delta - rec["gradient"]) < 1e-13
        assert np.all(np.array(rows) @ np.ones(3) == 0)
        assert abs(np.linalg.det(np.array(rows)[:, 1:])) == 1


def test_trace_and_inventory():
    prices = json.loads(Path(t.__file__).with_name("charge_energy.json").read_bytes())
    for key, panel in DATA["panels"].items():
        s, _ = t.c.r.c.launch_floor.setup(panel["setting"])
        h, u, _ = t.c.r.c.lapse.visits(s)
        e = (np.array(s.words) == 5).T @ s.electric / 2
        sums = np.array(panel["parity_sums"])
        np.testing.assert_allclose(
            sums, 2 * sum(e) + np.pi * np.arange(1, 3), rtol=0, atol=1e-12
        )
        ref = prices["panels"][key]
        duration = np.reshape(ref["duration_per_count"], (2, 3))
        assert max(abs(sums - 2 * duration.sum(1))) < 6 * ref["duration_radius"]
        a, b = [t.expm(-1j * (x + 0.4 * np.eye(6))) for x in h]
        np.testing.assert_allclose(b @ a, np.exp(-0.8j) * u, atol=1e-13, rtol=0)
