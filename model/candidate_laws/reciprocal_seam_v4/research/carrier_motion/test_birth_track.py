"""Joint outcome, surface optics and conditional reset tests for a strict opening."""

from itertools import pairwise

import numpy as np
import pytest
from scipy.signal.windows import chebwin

from . import birth_paths as paths
from . import birth_track as track
from . import born
from .test_birth_beat import MARKS, gates, match
from .test_motion import saved


def test_moving_centres_and_discarded_marks():
    M, b = gates()
    q = track.make()
    match(q, saved("birth_track"))
    assert q["comparison"]["max_velocity_difference"] < 9e-7
    assert q["comparison"]["max_position_difference"] < 2.5e-6
    data = saved("birth_colour_signs")
    assert data["positions"] == [list(k) for k in track.PAIRS]
    for observations, home, site in zip(
        data["panels"], q["panels"], (0, 4), strict=True
    ):
        p, _, _ = track.recover(observations, data["shots"], list(MARKS), "ignored")
        assert home["track"]["first_three_minimum_singular_lower"] > 0.114
        assert max(home["track"]["velocity_radius"]) < 0.00045
        assert home["unmarked_control"]["reserve_failures"] == 8
        assert min(home["unmarked_control"]["largest_held_per_stop"]) > 0.16
        hit = np.array([site not in z for z in track.PAIRS])
        table = np.array(
            [abs(np.linalg.matrix_power(M, j)[hit, :]) ** 2 for j in data["delays"]]
        ).sum(axis=1)
        held = np.array(
            [
                row["yes"]
                for row in sorted(observations["pilots"], key=lambda z: z["pair"])
            ]
        ).T
        assert abs(held / data["shots"] - table).max() < track.EPS
        assert np.linalg.matrix_rank(np.vstack((table[:19], np.ones(20)))) == 20
        for i, n in enumerate(MARKS.values()):
            true = abs(np.linalg.matrix_power(M, n) @ b) ** 2
            assert abs(p[i] - true).max() < home["calibrated"]["bin_radius"]
            sig = next(r for r in observations["records"] if r["tag"] == q["order"][i])
            assert (
                abs(table @ true - np.array(sig["ignored"]) / data["shots"]).max()
                < track.EPS
            )
            untouched = [
                np.linalg.norm((np.linalg.matrix_power(M, n + k) @ b)[hit]) ** 2
                for k in data["delays"]
            ]
            assert (
                abs(np.array(untouched) - np.array(sig["quiet"]) / data["shots"]).max()
                < track.EPS
            )
    bad = dict(data["panels"][0])
    bad["pilots"] = bad["pilots"][:-1]
    with pytest.raises(ValueError, match="Sharp"):
        track.recover(bad, data["shots"], list(MARKS), "ignored")


def test_independent_pair_geometry_and_all_kernels():
    # Closed two-parameter five-site calibration. The source uses individual
    # carrier apertures and integrates the spectra of both legs numerically.
    g = 1 / np.sqrt(5)
    a, b = np.sqrt((1 - g) / 2), np.sqrt((1 + g) / 2)
    p = np.array([[0, -2 * b], [a, -b], [0, 0], [a, b], [a + b, b]])
    coord = np.array(
        [
            np.r_[(p[i] + p[j]) / 2, np.linalg.norm(p[i] - p[j]) / 2]
            for i, j in born.SITES
        ]
    )

    # Only distances are frame independent.
    def dist(x):
        return ((x[None, :] - x[:, None]) ** 2).sum(axis=2)

    d = dist(coord)
    source = saved("birth_surface_signs")
    z = {k: track.signal(v, source["digits"]) for k, v in source["probes"].items()}
    x, _ = track.frame(z["turned"][0])
    np.testing.assert_allclose(dist(x), d, atol=1e-9, rtol=0)
    r = dist(p)
    first, last = np.array(born.SITES).T
    for j, t in enumerate(source["lags"]):
        u = complex(3, t) ** 2
        assert np.max(abs(z["turned"][j] - 9 / (u + d))) < track.WAVE
        raw = (
            9
            / np.sqrt(u + r[np.ix_(first, first)])
            / np.sqrt(u + r[np.ix_(last, last)])
        )
        assert np.max(abs(z["raw"][j] - raw)) < track.WAVE
    # The inverse must work with all other columns absent.
    sparse = z["turned"][0].copy()
    sparse[:, [i for i in range(10) if i not in track.IDX]] = np.nan
    np.testing.assert_allclose(track.frame(sparse)[0], x)
    ctl = saved("birth_track")["field"]
    assert ctl["controls"]["raw"]["different_pairs"] == 43
    assert ctl["controls"]["no_delay"]["different_pairs"] == 41
    assert ctl["moving_tests"] == 80
    assert ctl["max_moving_error"] < ctl["moving_radius"] < 3.1e-6


def test_nonselective_and_retained_measurements():
    M, b = gates()
    q = paths.make()
    match(q, saved("birth_paths"))
    raw = saved("birth_paths_signs")
    stamps = saved("birth_beat")["panels"]
    a, e = [
        paths.read(d, raw, c, j == 0)
        for j, (d, c) in enumerate(zip(raw["panels"], stamps, strict=True))
    ]
    assert a[0] == e[0] == list(MARKS)[:4] and a[2] == e[2]
    assert q["certified_types"] == 1196
    assert q["max_velocity_difference"] < 8e-6
    Y = track.pilot_frame()[track.LIFT]
    V = np.linalg.matrix_power(M, 2)
    # All four-position probabilities from sequential selective projections.
    first = abs(b) ** 2
    t = abs(M) ** 2
    model = np.einsum("i,ji,kj,lk->ijkl", first, t, t, abs(V) ** 2)
    sample = np.zeros_like(model)
    for path, n in a[2].items():
        sample[tuple(track.PAIRS.index(z) for z in path)] = n / raw["trials"]
    assert np.max(abs(model - sample)) < 3.5e-7
    steps = Y[None, :, :] - Y[:, None, :]
    volumes = np.einsum(
        "ijka,kla->ijkl", np.cross(steps[:, :, None, :], steps[None, :, :, :]), steps
    )
    certified = abs(volumes) > 1e-7
    assert abs(model[certified].sum() - q["certified_fraction"]) < 3.5e-7
    assert np.max(abs(model.sum(axis=(0, 1, 2)) - abs(V @ V @ b) ** 2)) > 0.01
    assert q["example"]["minimum_singular_lower"] > 0.3
    with pytest.raises(ValueError):
        paths.decode([0, 0, 0, 0], False)


def test_every_reset_on_the_full_registered_sector():
    U, _ = gates()
    raw = saved("birth_paths_signs")
    n = 2049
    window = chebwin(n, 160)
    weight = (
        window / window.sum() * np.exp(-1j * np.arange(n) * raw["reference_frequency"])
    )
    # Direct complex-frequency sum from the independent sector, no sampling.
    t = np.eye(20)
    prob = []
    for _ in range(n + 2):
        prob.append(abs(t) ** 2)
        t = U @ t
    for ix, bank in enumerate(raw["panels"]):
        hit = np.array([(0 if ix == 0 else 4) not in z for z in track.PAIRS])
        remote = np.array(prob)[:, hit, :].sum(axis=1)
        waves = np.stack([weight @ remote[k : k + n] for k in range(3)])
        for z in bank["clocks"]:
            gap = MARKS[z["to"]] - MARKS[z["from"]]
            for pair in z["markers"]:
                idx = track.PAIRS.index(paths.decode(pair["read"], ix == 0))
                for k, key in ((0, "first"), (gap, "last")):
                    observed = complex(
                        *(2 * np.array(pair[key]) / raw["clock_trials"] - 1)
                    )
                    assert abs(observed - waves[k, idx]) < 2.3e-7
    for (a, b), band in zip(
        pairwise(list(MARKS.values())[:4]),
        saved("birth_paths")["common_intervals"],
        strict=True,
    ):
        assert band[0] < (b - a) * 2.56466 < band[1]
