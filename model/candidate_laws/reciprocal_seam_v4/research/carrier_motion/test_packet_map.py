"""Independent checks of the exterior reconstruction. Keep the failed inverses."""

from copy import deepcopy
from itertools import combinations

import numpy as np
import pytest

from . import packet_audit as audit
from . import packet_compare as check
from . import packet_grid
from . import packet_map as fit
from .outer_check import read


def panels():
    raw = read("packet_returns")["labs"]
    ref = read("outer_returns")["surveys"]
    for h in "PW":
        yield h, fit.train(raw[h], ref[h])


def test_stationary_kernels_cover_exactly_one_direction_of_the_centre():
    axes = read("local_axes")
    for h, cal in panels():
        w = np.array([axes["homes"][h]["words"][s] for s in fit.NAMES])
        silent = cal["silent"]
        # Three disjoint witness leaves. Their centroid changes are parallel.
        leaves = [fit.NAMES.index(x) for x in "KHY"]
        np.testing.assert_array_equal(silent[:, leaves], np.eye(3, dtype=int))
        v = silent @ w
        assert np.all(abs(v) == 1) and (v[:, :1] == v).all()
        assert set(w.sum(1)) == {0, 1}
        assert (
            cal["rank5"] < 1e-5
            and np.max(abs(fit.unit(cal["park"] @ silent.T))) < 6 * fit.EPS
        )
        assert np.min(np.max(abs(fit.unit(cal["free"] @ silent.T)), axis=0)) > 0.028


def test_removing_a_late_row_erases_a_launch_direction():
    for _, cal in panels():
        for length in (7, 8):
            for z in combinations(cal["late"], length):
                a = cal["free"][list(z)]
                a = a[:, 1:] - a[:, :1]
                if length == 7:
                    with pytest.raises(ValueError, match="rank"):
                        fit.inverse(a, a[:, 0], 10, 10)
                else:
                    assert fit.inverse(a, a[:, 0], 10, 10)[2] < 4e-5
        # One idle record can never replace all three released rows.
        a = cal["park"]
        with pytest.raises(ValueError, match="rank"):
            fit.inverse(a[:, 1:] - a[:, :1], a[:, 0], 10, 10)


def test_launch_keys_are_unavailable_to_the_decoder(monkeypatch):
    def locked(k):
        if k == "packet_returns":
            data = read(k)
            del data["key"]
            return data
        assert k not in ("packet_trials", "packet_sites", "packet_grid")
        return read(k)

    monkeypatch.setattr(fit, "read", locked)
    assert fit.make() == read("packet_map")


def test_adversarial_trial_order_and_corruption():
    t = read("packet_trials")
    g = read("packet_grid")
    for h, cal in panels():
        data = read("packet_map")["homes"][h]
        align = (np.eye(3), np.zeros(3))
        a = t["reports"][h]

        def get(x, data=data, cal=cal, align=align):
            return check.decode(data, cal, x, t["shots"], align)[0]

        np.testing.assert_allclose(get(a)[::-1], get(a[::-1]), atol=1e-12)
        with pytest.raises(ValueError):
            get(np.array(a, object)[:, :7])
        with pytest.raises(ValueError):
            get([[t["shots"] + 1] * 8])
    wrong = deepcopy(g)
    wrong["allocation"][0][0] += 1
    with pytest.raises(AssertionError):
        check.cube(read("packet_map")["homes"]["P"], wrong)


def test_constant_displacement_cannot_fill_the_box():
    for data in read("packet_map")["homes"].values():
        x = np.array(data["positions"])
        v = np.array(data["certificate"]["terminal"]) @ x - x
        assert (
            fit.volume(np.c_[x, v], data["certificate"]["calibration_error"][-1])[
                "ball"
            ]
            > 0.0077
        )
        with pytest.raises(ValueError, match="No certified volume"):
            fit.volume(np.c_[x, 0 * v], 0)


def test_frozen_code_and_both_readers():
    assert packet_grid.make() == read("packet_grid")
    s = check.make()
    assert s == read("packet_compare")
    assert s["cube"]["half_width"] > 0.0056
    for row in s["grid"]["readings"].values():
        assert row["correct"] == 729 and row["total_bound"] < 0.00289
        assert row["min_weight"] > 0.0019 and row["error"] < 1.54e-6
    assert s["clock_sampling"] < 3e-13 and s["sampling"] < 2.2e-20 and s["tail"] < 8e-18


def test_angles_clocks_sites_and_width():
    s = read("packet_compare")
    assert s["comparison"]["velocity"] < 0.00021
    for h, data in read("packet_map")["homes"].items():
        for p in data["packets"]:
            assert p["clock"]["matched"] == [5, 10]
            np.testing.assert_allclose(np.sum(p["prob"], axis=1), 1, atol=1e-12)
        a = s["sites"][h]
        assert a["frequency_gap"] < 3.43e-6 and a["position_gap"] < 1.43e-6
        assert a["terminal_sd_floor"] > 0.061
    wrong = read("local_axes")
    wrong["W_to_P"] = np.eye(3)
    with pytest.raises(AssertionError):
        check.placement(read("packet_map")["homes"], wrong)


def test_independent_forward_evolution():
    s = audit.make()
    assert s == read("packet_audit") and s["path_error"] < 6e-13
    assert s["max_displacement"] < 0.433
    for d in s["homes"].values():
        assert d["blinded"] < 1.4e-9 and d["launched"] < 1.64e-9
        assert d["crossings"] < 3.1e-6 and d["terminal"] < 6.9e-6


def test_maxwell_contrast_at_fixed_centres(monkeypatch):
    from . import packet_contrast as contrast

    result = contrast.make()
    assert result == read("packet_contrast")
    assert result["min_weight"] > 0.008 and result["correction"] < 0.0016
    for home in result["homes"].values():
        assert home["minimum_change"] > 0.0124
    # A normalized direction which moves the starting point cannot
    # be used in place of the certified near-kernel vector.
    monkeypatch.setattr(contrast, "VECTOR", [10**8, -(10**8)] + [0] * 7)
    with pytest.raises(AssertionError):
        contrast.make()
