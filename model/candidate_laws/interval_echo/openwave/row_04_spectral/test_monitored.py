import numpy as np
import pytest
from scipy.linalg import expm

from . import raw_verify as raw
from .monitored import bank, run


def test_identical_presence_reports_can_leave_different_signed_states():
    # Keep both signs in four independent raw history bins. The signed
    # terminal meter detects the difference on this elementary two-tip input.
    dark = np.array([1, -1]) / np.sqrt(2)
    hit = np.outer(dark, dark)
    effects = np.stack((hit, np.eye(2) - hit))
    visits = [np.eye(2)] * 3
    shared = bank(dark, visits, effects, np.ones(2, dtype=int), 2)
    split = bank(dark, visits, effects, np.arange(2), 2)
    np.testing.assert_allclose(shared, [[0, 0], [0, 0], [0, 0], [1, 0]], atol=2e-15)
    np.testing.assert_allclose(split, [[.25, .25], [0, 0], [0, 0], [.25, .25]], atol=2e-15)


@pytest.fixture(scope="module")
def result():
    return run()


def test_original_start_transcripts_on_both_sources(result):
    assert result["exposures"] == (1, 7, 37, 150)
    assert result["cohorts"][-1] == {"strength": 0, "disposition": "inconclusive_clock"}
    assert 0 < result["commissioning_exhaustion"] < 1e-25
    for row in result["cohorts"][:-1]:
        for arm in row["transcripts"].values():
            records = np.asarray(arm["all_records"])
            assert records.shape == (arm["alphabet"]**3, 8)
            assert records.sum() + result["commissioning_exhaustion"] == pytest.approx(1, abs=2e-10)
        assert row["measured_floor"] > .99419
        native = row["transcripts"]["native"]["all_three"]
        assert sum(native) >= row["protected_weight"] - 2e-10
        assert native[-1] * 8 == pytest.approx(row["protected_weight"], abs=2e-10)
        assert row["transcripts"]["split"]["all_three"][-1] < .046


def test_every_native_record_against_the_raw_seam_oracle(result):
    tree = raw.component(0)
    paths = tree.words
    written = [{tuple(sorted(e)) for e in zip(path, path[1:])} for path in paths]
    codes = np.array([4 * ((0, 5) in w) + 2 * ((1, 5) in w) + int(p[-1] == 5)
                      for w, p in zip(written, paths, strict=True)])
    words = raw.read_json(raw.DONOR / "analyzers.json")
    release = raw.read_json(raw.HERE / "donor_release.json")
    cases = {(c["strength"], c["column"]): c for c in result["cohorts"] if "column" in c}
    driver = dict(raw.spectroscopy())
    eye = np.eye(len(paths))
    center = np.diag(tree.sites == 5).astype(float)
    even = {}
    for tip in (9, 11):
        query = np.zeros_like(eye)
        for i, path in enumerate(paths):
            if len(path) >= 2 and path[-2:] == (5, tip):
                j = paths.index(path[:-1])
                query[np.ix_([i, j], [i, j])] = .5
        even[tip] = query
    for setting in release["launches"][:-1]:
        k = setting["strength_in_simulator"]
        ratio = k / setting["clock_calibration"][0]
        step = expm(-4j * words["step"] * ratio * tree.h2)
        flights = [expm(-.5j * k * dt * tree.h2) for dt in (1, 6, 30, 113)]
        for column, selected in driver.items():
            state = eye[:, paths.index((0,))].astype(complex)
            for angles in words["pulses"][column]["angles"]:
                state = step @ state
                for port, angle in zip(words["ports"], angles, strict=True):
                    state[tree.sites == port] *= np.exp(-1j * ratio * angle)
            rays = state[:, None] * np.sqrt(1 - result["commissioning_exhaustion"])
            for flight in flights[:-1]:
                arrived = flight @ rays
                rays = np.column_stack([v * (codes == c) for v in arrived.T for c in range(8)])
            rays = flights[-1] @ rays
            prefix = (0, 1) in tuple(zip(selected[0], selected[0][1:]))
            same = np.diag([((0, 1) in w) == prefix for w in written]).astype(float)
            bins = []
            # Direct sequential meter on amplitudes, including each failure.
            for keep in (same, eye-center, eye-even[9], eye-center, eye-even[11], even[9], center):
                passed = keep @ rays
                bins.append(np.sum(abs(rays - passed)**2, axis=0))
                rays = passed
            bins.append(np.sum(abs(rays)**2, axis=0))
            stored = cases[k, column]["transcripts"]["native"]["all_records"]
            np.testing.assert_allclose(np.asarray(bins).T, stored, atol=2e-10, rtol=0)
