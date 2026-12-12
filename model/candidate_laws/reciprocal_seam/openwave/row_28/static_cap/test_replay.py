"""Verify calibration without invoking the LDC cap-lapse prediction."""

from itertools import combinations
import json
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

if __package__:
    from . import replay
else:
    import replay

import numpy as np
import pytest


def eliminate_speed(rows, key):
    return [
        (a[key] ** 2 - b[key] ** 2)
        / (b["share"] * a[key] ** 2 - a["share"] * b[key] ** 2)
        for a, b in combinations(rows, 2)
        if a["centre"] == b["centre"] and a["accepted"] and b["accepted"]
    ]


class Independent(unittest.TestCase):
    @pytest.mark.collider
    @patch.dict(sys.modules)
    def test_rebuild_before_reference(self):
        # The light and vacuum instruments both expose a top-level chart.
        # Use the modules from this instrument and restore prior imports.
        for name in ("caps", "chart", "control", "screen", "vacuum"):
            sys.modules.pop(name, None)
        with patch.object(sys, "path", [str(replay.LDC), *sys.path]):
            import caps
        original = Path.read_bytes

        def blind(p):
            if p.name == "results.json":
                self.fail("Published ratios available at acquisition")
            return original(p)

        with (
            patch.object(Path, "read_bytes", blind),
            patch.object(caps.Cap, "light_time", side_effect=AssertionError),
            patch.object(caps, "boost_energy", side_effect=AssertionError),
        ):
            raw = replay.acquire(replay.LDC, None)
        replay.verify(replay.normalize(replay.compare(raw, replay.LDC)))

    def test_disk_quadrature(self):
        a = np.array([2.0, 4.0, 1.0, 3.0])
        # Equal angles group a total area of three. The layer midpoints
        # in pi*r² are 1.5, 5 and 8.5 for inside, middle, outside.
        t = replay.disk(a, np.array([0.1, 0.2, 0.1, 0.3]), 2.0)
        np.testing.assert_allclose(
            t,
            [
                8.5 / np.sqrt(10 * np.pi) / 4,
                5 / np.sqrt(10 * np.pi) / 4,
                8.5 / np.sqrt(10 * np.pi) / 4,
                1.5 / np.sqrt(10 * np.pi) / 4,
            ],
        )

    def test_two_dimensional_identity(self):
        theta = np.linspace(0, 1, 15)
        for edge in (1.1, 1.5, 1.8):
            measured = replay.angular_disk(theta, edge, 1.0, 1.0)
            conformal = (np.cos(theta) - np.cos(edge)) / np.sin(edge)
            np.testing.assert_allclose(
                measured / conformal, np.sqrt(1 - np.sin(edge / 2) ** 2)
            )

    def test_common_gain(self):
        data = json.loads(replay.OUT.read_bytes())
        for k, model in data["charts"].items():
            rows = model["rows"]
            val = eliminate_speed(rows, "counted")
            np.testing.assert_allclose(
                eliminate_speed(rows, "alternate"), val, atol=1e-7
            )
            if k == "L3_registered":
                for centre, target in (("pentagon", 0.494741), ("generic_1", 0.524359)):
                    pair = [r for r in rows if r["centre"] == centre and r["accepted"]]
                    self.assertEqual([r["nominal"] for r in pair], [0.2, 0.3])
                    np.testing.assert_allclose(
                        eliminate_speed(pair, "counted"), [target], atol=1e-6
                    )
            expected = {
                "L3_registered": (2, 0.494741, 0.524359),
                "L3_full": (12, 0.381742, 1.118064),
                "conformal": (12, 0.937157, 1.026828),
            }
            np.testing.assert_allclose(
                [len(val), min(val), max(val)], expected[k], atol=1e-6
            )

    @pytest.mark.collider
    def test_pure_mode_exclusion(self):
        data = json.loads(replay.OUT.read_bytes())
        published = json.loads((replay.LDC / "results.json").read_bytes())
        for name, bank in data["charts"].items():
            source = (
                published["control"]["conformal"]["mesh_3"]
                if name == "conformal"
                else published["charts"][name]
            )["clock"]
            retained = []
            for row, raw in zip(bank["rows"], source["rows"], strict=True):
                trial = dict(zip(source["columns"], raw, strict=True))
                self.assertEqual(
                    (trial["centre"], trial["share_nominal"]),
                    (row["centre"], row["nominal"]),
                )
                if trial["pure_modes"] == 0:
                    retained.append(row)
            result = replay.summarize(retained)
            np.testing.assert_allclose(
                result["counted"]["coefficient"],
                bank["summary"]["counted"]["coefficient"],
            )
            expected = {
                "L3_registered": (5, 0.033631, 0.158229),
                "L3_full": (9, 0.012443, 0.166801),
                "conformal": (6, 0.005203, 0.174768),
            }
            np.testing.assert_allclose(
                [
                    result["resolved"],
                    result["counted"]["rms_to_share"],
                    result["counted"]["rms_to_unit"],
                ],
                expected[name],
                atol=1e-6,
            )

    def test_changed_meter(self):
        data = json.loads(replay.OUT.read_bytes())
        row = data["charts"]["L3_registered"]["rows"][0]
        self.assertTrue(row["accepted"])
        original = 2 * np.pi * row["flat_energy"] / row["modular"]
        self.assertAlmostEqual(original, row["counted"], places=8)
        row["modular"] *= 2
        with self.assertRaises(AssertionError):
            replay.verify(data)
