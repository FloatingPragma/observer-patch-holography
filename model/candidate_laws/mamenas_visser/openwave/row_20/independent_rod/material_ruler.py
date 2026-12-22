"""Compare keyed relay ranges and independent marked-material visits at the charge ports."""

import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from model.executable_model import federation
from ...observer_atlas.smart_batch.records import digest
from ..comparison_green.instrument import one_contact
from ..boundary_arrival import transfer
from . import measure as relay


def walk(exe, edges, targets, seed, starts):
    rows = [f"{len(edges)} {starts} {seed}", " ".join(map(str, targets))]
    rows.extend(" ".join(map(str, (len(row), *row))) for row in edges)
    proc = subprocess.run(
        [exe], input="\n".join(rows), text=True, capture_output=True, check=True
    )
    moves, *masks = map(int, proc.stdout.split())
    assert len(masks) == 8 and sum(masks) == starts
    bands = []
    for i in range(3):
        count = sum(n for mask, n in enumerate(masks) if mask & (1 << i))
        bands.append(transfer.binomial_band(count, starts))
    return dict(
        seed=seed, starts=starts, moves=moves, visit_mask_counts=masks, hit_bands=bands
    )


def acquire():
    prior_file = relay.HERE / "records.json"
    prior = json.loads(prior_file.read_bytes())
    board = federation(2)
    survey = prior["cohorts"]["2"]
    ports = [12 * c + p for c, p in survey["sites"]]
    targets = ports[1:]
    assert ports == [0, 27, 192, 207]
    assert [r["port"] for r in prior["original_source_work"]["stations"][0]] == targets[
        :2
    ]
    light = survey["half_return_ticks"][:3]
    k = len(transfer.schedule(board))
    for pair in ((0, 1), (1, 0)):
        table = one_contact((0, 1), *pair, "retained")
        np.testing.assert_allclose(table[:, 1:3], 0.25)
        delivered = one_contact((0, 1), *pair, "delivered")
        np.testing.assert_allclose(delivered.sum(axis=1), table.sum(axis=1), atol=1e-13)
        np.testing.assert_allclose(
            delivered.sum(axis=0), np.eye(4)[2 * pair[0] + pair[1]], atol=1e-13
        )
    # Probability of a target before return conditional on leaving home.
    exact = [
        transfer.boundary(board, target, 0, k)[2] * 2 * k / board.degree[0]
        for target in targets
    ]
    panels = []
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "excursion"
        subprocess.run(
            [
                "c++",
                "-O3",
                "-std=c++17",
                str(relay.HERE / "material_excursions.cpp"),
                "-o",
                exe,
            ],
            check=True,
        )
        edges = [sorted(n) for n in board.neighbours]
        guide = [
            [p for p in (i - 1, i + 1) if 0 <= p <= max(light)]
            for i in range(max(light) + 1)
        ]
        for seed in (200291, 200323):
            light_banks = []
            rng = np.random.default_rng([seed, 1])
            for distance in light:
                echo = relay.echo(list(range(distance + 1)), guide, rng)
                assert echo["correct"] and not echo["wrong"]
                assert echo["roundtrip_ticks"] == 2 * distance
                light_banks.append(echo)
            sample = walk(exe, edges, targets, seed, 2**17)
            control = walk(exe, guide, light, seed + 1, 2**17)
            for bank, law in ((sample, exact), (control, 1 / np.array(light))):
                for (_, lo, hi), p in zip(bank["hit_bands"], law, strict=True):
                    assert lo <= p <= hi
            # If both instruments range one common distance, d_i * p_i
            # is constant on the three targets, regardless of length unit.
            scales = [
                [d * lo, d * hi]
                for d, (_, lo, hi) in zip(light, sample["hit_bands"], strict=True)
            ]
            assert max(v[0] for v in scales) > min(v[1] for v in scales)
            panels.append(
                dict(
                    material=sample,
                    line_control=control,
                    guide_keyed_echoes=light_banks,
                    common_scale_intervals=scales,
                )
            )
    return dict(
        source_work_and_keyed_survey_sha256=digest(prior_file),
        ports=ports,
        keyed_half_returns=light,
        native_retained_hit_probabilities=np.round(exact, 12).tolist(),
        original_work_ports=targets[:2],
        stations=panels,
    )
