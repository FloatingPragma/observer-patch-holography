"""Check the sign records independently and compare the two polarizations."""

import json

import numpy as np

from . import cut_carrier as c

RESULT = json.loads((c.HERE / "cut_carrier.json").read_bytes())


def test_direct_phase_sum():
    # Two bands together give a Fourier polynomial of degree ≤n+1+|d|.
    # Midpoints avoid choosing eigenvectors at the exact crossing.
    m = 2048
    k = 2 * np.pi * (np.arange(m) + 0.5) / m
    s = np.sin(k / 2) ** 2
    eig = np.sqrt(1 + s) * np.cos(k / 2) - 1j * s
    h = np.cumprod(np.vstack([np.ones(m), np.tile(eig, (770, 1))]), axis=0)
    rows = c.acquire()
    distances = [d for h0, d in rows if h0 == "A+"]
    phase = np.outer(distances, k)
    z = (np.cos(phase) + 1j * np.sqrt(2 * s / (1 + s)) * np.sin(phase)) / m
    ref = np.stack([z, 2 * s * z]) @ h.T
    opposite = ref[:, ::-1]
    assert distances == sorted(distances)
    for j, d in enumerate(distances):
        for a in "AD":
            assert np.max(abs(rows[a + "+", d] - ref[:, j])) < 7e-13
            assert np.max(abs(rows[a + "-", d] - opposite[:, j])) < 7e-13


def test_edge_and_sign():
    assert (
        max(abs(np.array(RESULT["measured_edges"]) - RESULT["expected_edges"])) < 1e-8
    )
    for m in RESULT["frequency"].values():
        assert abs(m["measured"] - m["predicted"]) < 6e-4
        assert m["resolution"] < 4e-8
    assert (
        RESULT["frequency"]["1"]["measured"]
        > 12 * RESULT["frequency"]["-1"]["measured"]
    )


def test_directions():
    rows = RESULT["N64"]
    for v in rows.values():
        assert abs(v["opposite"] - v["reference"]["angular_delay"]) < 5e-5
        assert abs(v["matched"] - v["reference"]["symmetric_delay"]) < 2e-5
        assert abs(v["reference"]["observed"]) < 5e-9
    assert rows["DB"]["both_plus"][1] < -1.63
    assert rows["DG"]["both_plus"][1] > 1.63
    assert 0.57 < RESULT["upper_unpolarized"] < 0.59


def test_profiles():
    m = RESULT["retarded_shape"]
    assert m["signal_error"] < 2e-8
    assert m["max_repeat_difference"] < 2e-12
    assert len(m["independent_arms"]) == 10
    for name, limit in [("shapes", 0.0014), ("independent_arms", 0.00073)]:
        for a in m[name].values():
            assert a["peak"] == a["prediction"]
            assert a["fractional_profile_error"] < limit
            assert a["margin"] > 1.5e-5


def test_frequency_grid_and_analytic_spectrum():
    rows = c.acquire()
    rows = {
        k: v
        for k, v in rows.items()
        if k[0].startswith("D") and abs(k[1]) in (0, 64, 65, 130, 256)
    }
    tapes = c.ordered(rows)
    for n in [32, 64]:
        fine = c.Reader(tapes, n, 192)
        run = c.Reader(tapes, n)
        for d in (0, 64, 65, 130, 256):
            k = run.p / n
            u = np.cos(k)
            phase = d * 2 * np.arccos(-np.sqrt(2) * np.sin(k / 2))
            a = (
                np.sqrt(1 + 1 / u)
                / (2 * np.pi)
                * (np.cos(phase) + 1j * np.sqrt(2 * u / (1 + u)) * np.sin(phase))
            )
            only = np.stack([a, 2 * u * a])
            assert np.max(abs(only - run.band["D+", d])) < 5e-8
            wave = fine.history @ fine.sky("D", d)
            profile = run.history @ run.sky("D", d)
            assert np.max(abs(wave - profile)) < 1e-7
