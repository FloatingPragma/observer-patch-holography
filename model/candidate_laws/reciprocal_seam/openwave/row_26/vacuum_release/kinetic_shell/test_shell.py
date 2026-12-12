"""Counter-only shell checks, with a planted positive control."""

from hashlib import sha256
import json
from math import cos, sqrt

import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.kinetic_shell.measure import (
    COPIES,
    HERE,
    STEP,
    read,
)


def test_rest_energy_positive_control_and_sign():
    # Choose E0=0.6, c*p1=0.25. The baseline can carry any common offset.
    for initial in (0.05, 0.35):
        counts = [
            round(COPIES * (initial + (sqrt(0.6**2 + (0.25 * j) ** 2) - 0.6) / 3))
            for j in range(4)
        ]
        r = read(counts)
        assert not r["disjoint"]
        lo, hi = r["forecast"]["baseline_energy"]
        assert lo < 0.6 < hi
    with pytest.raises(ValueError):
        read([0, 0, 0, 0])
    with pytest.raises(ValueError):
        read([1, 5, 4, COPIES + 1])


def test_counter_replay_and_phase_check():
    data = json.loads((HERE / "readings.json").read_text())
    bank = (HERE.parent / "band_drift/readings.json").read_bytes()
    assert data["prior_sha256"] == sha256(bank).hexdigest()
    ref = next(
        p
        for p in json.loads(bank)["packets"]
        if p["observer"] == 228 and p["width"] == 5.25
    )
    assert set(data["charge_in_thirds"]) == {"-3", "1", "0"}
    for q, t in data["charge_in_thirds"].items():
        r = read(t["odd"], t["reverse"])
        assert {"odd": t["odd"], "reverse": t["reverse"], **r} == t
        assert r["shifted_disjoint"]
        assert r["disjoint"] and r["held"][1] < r["forecast"]["third"][0]
        # Independent reconstruction from the earlier phase experiment.
        signal = ref["signals"][q]
        b = (12 * signal["radial_mobility"] - signal["gain"]) / 3
        a = signal["gain"] - b
        assert min(a, b) > 0
        for j, key in enumerate(("first", "second", "held"), 1):
            lo, hi = r["held"] if key == "held" else r["forecast"][key]
            assert lo < a * (1 - cos(j * STEP)) + b * (1 - cos(2 * j * STEP)) < hi


def test_ratio_bound_and_plateau():
    for a, b in ((1, 0), (0, 1), (16, 1), (9, 4)):
        A, C, D = a + 4 * b, a + 16 * b, a + 64 * b
        assert 25 * C * C - 16 * A * D == 9 * (a - 16 * b) ** 2
        assert A * D < 5 * C * C


def test_moving_positive_control():
    # A small but resolved offset of the initial momentum.
    def energy(j):
        return sqrt(0.6**2 + (0.25 * j + 0.00025) ** 2)

    def counter(j):
        return round(COPIES * (0.08 + (energy(j) - energy(0)) / 3))

    r = read([counter(j) for j in range(4)], counter(-1))
    assert not r["shifted_disjoint"]
    assert 0.002 <= r["offset_bound"] < 0.01
