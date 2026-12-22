"""Test signed displacement on a radar-ranged open path over formed material."""

import gzip
import json
from itertools import pairwise

import numpy as np

from ...row_02.common_recoil import __main__ as bench
from .records import counts, digest, radius

SEEDS = (302021, 302023)
SHOTS = 2**19
X = np.arange(-2, 3)
STOPS = (1, 2, 3)
KICKS = (0, 1, -1)
VELOCITY_CLOCK_STEP = 0.25


def acquire():
    archive_path = bench.sphere.HERE / "formation.json.gz"
    assert digest(archive_path) == bench.FORMATION
    formed = json.loads(gzip.decompress(archive_path.read_bytes()))
    donors = []
    for level, region in formed["levels"].items():
        for cell in region["cells"]:
            if sum(bench.sphere.clock.rest.sphere.first_word(cell)) == 1:
                port, ring, stocks = bench.recovered(cell)
                np.testing.assert_allclose(
                    bench.translated(stocks) @ bench.translated(stocks).conj().T,
                    np.eye(5),
                    atol=1e-12,
                    rtol=0,
                )
                path = ring[-2:] + ring[:3]
                assert path[2] == port
                donors.append(([level, cell["cell"], port], ring, path))
    assert len(donors) == 18

    adjacency = np.diag(np.ones(4), 1) + np.diag(np.ones(4), -1)
    laplacian = np.diag(adjacency.sum(axis=0)) - adjacency
    energy, modes = np.linalg.eigh(-adjacency)
    init = np.array([0, 1, 1, 1, 0]) / np.sqrt(3)
    stations = []
    for seed in SEEDS:
        metrology, detector = [
            np.random.default_rng(s) for s in np.random.SeedSequence(seed).spawn(2)
        ]
        phase_plate, clock, guide_lines = {}, {}, {}
        for sign in KICKS:
            gradient = np.exp(1j * sign * np.pi / 2)
            phase_plate[str(sign)] = bench.xy(metrology, gradient)
            assert all(
                abs(2 * v["draws"][0] / bench.CAL - 1 - exact) <= radius(bench.CAL, 2)
                for v, exact in zip(
                    phase_plate[str(sign)].values(),
                    (gradient.real, gradient.imag),
                    strict=True,
                )
            )
            packet = init * gradient**X
            line = abs(modes.T @ packet) ** 2
            guide_lines[str(sign)] = counts(detector, line, SHOTS).tolist()
            hand = np.exp(-1j * energy * VELOCITY_CLOCK_STEP)
            clock[str(sign)] = bench.xy(metrology, line @ hand)
        # An independent reference sets the time and the sign of each quadrature.
        clock_reference = bench.xy(metrology, np.exp(-1j * VELOCITY_CLOCK_STEP))
        clock_y = [
            2 * clock[str(sign)]["Y"]["draws"][0] / bench.CAL - 1 for sign in KICKS
        ]
        ref_y = 2 * clock_reference["Y"]["draws"][0] / bench.CAL - 1
        assert abs(ref_y + np.sin(VELOCITY_CLOCK_STEP)) <= radius(bench.CAL, 2)
        assert abs(clock_y[0] - clock_y[1]) > 2 * radius(bench.CAL, 2)
        assert abs(clock_y[1] - clock_y[2]) <= 2 * radius(bench.CAL, 2)

        rows = []
        for origin, ring, path in donors:
            edges = {tuple(sorted(pair)) for pair in pairwise(path)}
            ranged = [
                r
                for r in bench.rod(metrology, ring)
                if tuple(sorted(r["edge"])) in edges
            ]
            assert len(ranged) == 16
            for edge in edges:
                retained = bench.one_contact(edge, 1, 0, "retained")
                posted = bench.one_contact(edge, 1, 0, "delivered")
                np.testing.assert_allclose(retained[:, 1:3], 0.25, atol=1e-12, rtol=0)
                np.testing.assert_allclose(posted[:, 2], 0.5, atol=1e-12, rtol=0)

            bank = {}
            for arm in ("posted", "retained", "weak", "guide"):
                by_stop = {}
                for stop in STOPS:
                    laws = {}
                    for sign in KICKS:
                        initial = init * np.exp(0.5j * np.pi * sign * X)
                        if arm == "guide":
                            out = modes @ (
                                np.exp(-1j * energy * VELOCITY_CLOCK_STEP * stop)
                                * (modes.T @ initial)
                            )
                            laws[sign] = abs(out) ** 2
                        else:
                            move = {"posted": 0.0, "retained": 0.5, "weak": 0.1}[arm]
                            step = np.eye(5) - move * laplacian / 4
                            laws[sign] = (
                                np.linalg.matrix_power(step, stop) @ abs(initial) ** 2
                            )
                    by_stop[str(stop)] = {}
                    expectations = [float(p @ X) for p in laws.values()]
                    for sign, p in laws.items():
                        read = counts(detector, p, SHOTS)
                        expected = float(p @ X)
                        observed = float(read @ X / SHOTS)
                        assert abs(observed - expected) <= radius(SHOTS, 4)
                        by_stop[str(stop)][str(sign)] = {
                            "positions": read.tolist(),
                            "mean_edges": observed,
                            "forecast": expected,
                        }
                    if arm == "guide":
                        assert expectations[1] > 2 * radius(SHOTS, 4) and expectations[
                            2
                        ] < -2 * radius(SHOTS, 4)
                    else:
                        np.testing.assert_allclose(
                            laws[1], laws[-1], atol=2e-13, rtol=0
                        )
                bank[arm] = by_stop
            rows.append(
                {"origin": origin, "path": path, "radar": ranged, "readings": bank}
            )
        stations.append(
            {
                "seed": seed,
                "phase_plate": phase_plate,
                "guide_clock": clock,
                "clock_reference": clock_reference,
                "guide_lines": guide_lines,
                "cells": rows,
            }
        )
    return {
        "formation_sha256": bench.FORMATION,
        "positions": X.tolist(),
        "shots": SHOTS,
        "clock_shots": bench.CAL,
        "guide_clock_units_per_offer": VELOCITY_CLOCK_STEP,
        "displacement_radius": radius(SHOTS, 4),
        "stations": stations,
    }
