from hashlib import sha256
import gzip
import json

import numpy as np

from . import __main__ as bench
from .instrument import apparatus, intensities, SHOTS
from .point_control import probabilities


def test_fourier_interferometer_cancellation_and_point_ambiguity():
    from model.executable_model import cell

    verts, directions = apparatus()
    triangle = verts[list(cell().faces()[0])]
    pos = triangle - triangle.mean(axis=0)
    for momentum in (0.4, np.sqrt(2), 3.0, 4.2):
        wave = np.exp(1j * momentum * directions @ pos.T)
        neutral = wave @ np.array([2, -1, -1]) / 9
        charged = wave @ np.array([-1, 2, 2]) / 9
        point = wave[:, 1] / 3
        assert abs(neutral.mean()) < 2e-13
        assert np.allclose(intensities(charged), intensities(point))
        for signal in (point, charged):
            p = probabilities(signal)
            assert np.isclose(
                p["attached"][0] - p["scrambled"][0], np.var(abs(signal) ** 2)
            )
            for bank in p.values():
                assert abs(sum(bank) - 1) < 2e-13


def test_all_starts_and_barycentric_radius_on_the_held_sphere():
    raw = gzip.decompress((bench.HERE / "counts.json.gz").read_bytes())
    report = json.loads((bench.HERE / "results.json").read_bytes())
    assert sha256(raw).hexdigest() == report["raw_sha256"]
    source = json.loads(raw)
    assert len(source["cells"]) == 160
    for cell in source["cells"]:
        for target, face in cell["faces"].items():
            if "reason" in face:
                continue
            assert 0 <= face["product_determinant_probability"] <= 1 / 6 + 1e-12
            for origin, arm in face["arms"].items():
                weights = face["effort"] if origin == "maintenance" else [1] * 3
                w = np.asarray(weights) / sum(weights)
                if target == "neutron":
                    expect = 1 / 3 - w[face["marks"].index(1)]
                else:
                    expect = w[face["marks"].index(0)] + w @ w / 2 - 1 / 6
                assert abs(expect - arm["moment_geometry"]) < 1e-10
                for lab in arm["labs"]:
                    for counts in lab.values():
                        assert np.min(counts) >= 0 and np.sum(counts) == SHOTS
                    assert np.sum(lab["prepared_colour"][1]) == 0
    for lab in report["labs"]:
        for level in lab["levels"].values():
            assert all(
                row["fourier_consistent"]
                for arm in level.values()
                for row in arm.values()
            )
        assert lab["level_13_physical"]["maintenance"]["neutron"]["fm2"][1] > 0
    for item in report["point_test"]["13"].values():
        for station in (0, 1):
            assert item["face"][station]["excess"][1] > 0
            assert (
                item["displaced_point"][station]["excess"][1]
                < 0
                < item["displaced_point"][station]["excess"][2]
            )
