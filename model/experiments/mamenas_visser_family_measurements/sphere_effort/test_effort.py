import json

import numpy as np

from .analyze import POPCOUNT, exact, run
from .census import BOOKINGS, FORMATION
from model.candidate_laws.mamenas_visser import candidate as law


def test_complete_public_census_and_detector_weights():
    raw = json.loads(BOOKINGS.read_bytes())
    deposit = json.loads((FORMATION / "patterns.json").read_bytes())
    shapes = {s["word"]: s for s in deposit["shapes"]}
    for level, data in raw["levels"].items():
        totals = np.array(data["shape_counts"])
        assert totals[:, 0].sum() == 20 * 4 ** int(level)
        assert np.all(totals[:, 1] <= 30 * totals[:, 0])
        hist = np.array(data["minority_port_histories"])
        assert np.all(hist[..., 3] <= np.minimum(hist[..., 1], hist[..., 2]))
        for word, (n, _, a, b, both) in zip(raw["shapes"], totals, strict=True):
            saved = shapes[word]["levels"][level]
            assert n == saved["cells"]
            assert both == sum(v[1] for v in saved["port_orbits"].values())
            assert both <= min(a, b) <= max(a, b) <= 12 * n


def test_order_and_sector_affect_same_recorded_count():
    incident = [
        [i for i, edge in enumerate(law.LABELLING) if p in edge] for p in range(12)
    ]
    joint = exact(incident) ** 2
    assert np.allclose(joint[:, :, 0], 0, atol=1e-13)
    assert np.ptp(joint[0, 0, POPCOUNT == 1]) > 0.05
    data = run()
    for level in ("12", "13"):
        for label, s in (("vacancy", 0), ("excess", 1)):
            rows = data["observer_counts"][level][label]
            for k, record in enumerate(rows["by_active_count"]):
                low, high = record["joint_99pct"]
                assert low <= joint[s][:, POPCOUNT == k].mean() <= high
            assert (
                rows["mean_turns_joint_99pct"][0]
                < 2.5
                < rows["mean_turns_joint_99pct"][1]
            )
    scores = data["forecast"]["brier_mean_squared_click_error"]
    assert (
        scores["registered_gates_without_a_fit"]
        < scores["sector_and_count"]
        < scores["count_only"]
    )


def test_gap_readouts_from_the_same_public_contrast():
    from .seam_spectrum import record

    report = record()
    for experiment in report["results"]:
        panels = experiment["panels"]
        for p in panels:
            for observer in p["readers"]:
                low, high = observer["joint_99pct"]
                assert low <= p["forecast"] <= high
        if experiment["source_squared_mismatch"] >= 0.64:
            for active, linear in ((panels[0], panels[1]), (panels[2], panels[3])):
                assert all(
                    a["joint_99pct"][0] > b["joint_99pct"][1]
                    for a, b in zip(active["readers"], linear["readers"], strict=True)
                )


def test_archive_byte_order_for_every_minority_history(tmp_path):
    from hashlib import sha256
    import subprocess

    from .census import HERE, decode

    incident = [
        [i for i, edge in enumerate(law.LABELLING) if p in edge] for p in range(12)
    ]
    encoded = bytearray()
    expected = np.zeros((2, 12, 32, 4), dtype=int)
    for sector in range(2):
        for port, edges in enumerate(incident):
            word = 1 << port if sector else 4095 ^ (1 << port)
            other = next(i for i in range(30) if i not in edges)
            for mask in range(32):
                signs = (1 << other) | sum(
                    1 << e for i, e in enumerate(edges) if mask & (1 << i)
                )
                a, b = (mask + port) % 2, (mask // 3 + sector) % 2
                clicks = (a << port) | (b << (port + 12))
                encoded += (
                    word.to_bytes(2, "little")
                    + signs.to_bytes(4, "little")
                    + clicks.to_bytes(3, "little")
                )
                expected[sector, port, mask] = (1, a, b, a * b)
    fixture = tmp_path / "first.internal"
    fixture.write_bytes(encoded)
    exe = tmp_path / "census"
    subprocess.run(
        ["c++", "-std=c++20", "-O2", str(HERE / "census.cpp"), "-o", str(exe)],
        check=True,
    )
    words, hist = decode(
        exe,
        fixture,
        incident,
        {"bytes": len(encoded), "sha256": sha256(encoded).hexdigest()},
    )
    np.testing.assert_array_equal(hist, expected)
    assert words[:, 1].sum() == 24 * sum(h.bit_count() + 1 for h in range(32))
