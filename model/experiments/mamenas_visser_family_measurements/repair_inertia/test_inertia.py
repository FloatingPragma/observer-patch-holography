import json

import numpy as np

from model.experiments.mamenas_visser import defect_field as field
from . import __main__ as lab


def test_localized_release_is_the_same_cubic_gate_and_independent_centroid():
    for phi in (0.16, 1.44, 1.9):
        coin = lab.material_coin(phi, 0, True)
        size, ticks = 256, 12
        plus_x = np.array([1, 1]) / np.sqrt(2)
        launch = lab.launch(size, 1, coin, massless=False)
        full = np.stack([np.kron(plus_x, s) for s in launch])[:, None, None, :]
        four_coin = np.kron(np.eye(2), coin)
        for i in range(ticks):
            full = field.sheet_step(
                full, four_coin, routed=True, reverse_order=i % 2 == 1
            )
        final = lab.trace_flight(launch, coin, ticks, True)
        np.testing.assert_allclose(
            abs(full[:, 0, 0, :]) ** 2 @ np.ones(4),
            abs(final) ** 2 @ np.ones(2),
            atol=1e-14,
        )
        drift, _ = lab.read_drift(
            np.sum(abs(launch) ** 2, axis=1), np.sum(abs(final) ** 2, axis=1), ticks
        )
        gap = -np.angle(coin[0, 0])
        assert abs(drift - lab.velocity_forecast(size, gap, ticks)) < 1e-12


def test_recorded_motion_and_null_controls():
    data = json.loads((lab.HERE / "results.json").read_text())
    panels = {r["arm"]: r for r in data["panels"]}
    for r in panels.values():
        for mesh in r["meshes"].values():
            assert mesh["prediction_in_both_curvature_intervals"]
    for name, sign in (("1.9/sector0/full", -1), ("1.9/sector0/linear", 1)):
        for read in panels[name]["meshes"]["4096"]["labs"]:
            assert min(sign * v for v in read["curvature_joint_interval"]) > 0
    for name in ("1.44/sector0/full/onsite", "0/sector0/full"):
        assert all(
            r["finite_mass"] is None for r in panels[name]["meshes"]["4096"]["labs"]
        )
    for row in data["mismatch_removed"][0]["labs"]:
        assert row["removed_joint_interval"][0] <= 0 <= row["removed_joint_interval"][1]
    for row in data["mismatch_removed"][1]["labs"]:
        assert row["removed_joint_interval"][0] > 1.99
