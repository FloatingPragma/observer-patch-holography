"""Blind late exterior inference. Controls stay separate from the public inversions."""

from copy import deepcopy
from functools import cache

import numpy as np
import pytest

from . import (
    outer_agreement,
    outer_check,
    outer_follow,
    outer_net,
    outer_space,
)
from . import (
    outer_echo as echo,
)
from .outer_check import read


def test_recover_from_reports_and_pilots_only():
    assert echo.make() == read("outer_echo")
    assert outer_net.make() == read("outer_net")
    assert outer_follow.make() == read("outer_follow")
    assert outer_space.make() == read("outer_space")
    assert outer_agreement.make() == read("outer_agreement")


def test_separate_signed_calculation():
    result = outer_check.make()
    assert result == read("outer_check")
    assert result["integration"] < 5e-13
    assert result["second_launch"]["minimum_crossing"] > 0.41
    for row in result["passages"]:
        assert row["routes"]["T"] == "PPVXTT"
        for card in row["errors"].values():
            assert max(card["pilot_error"], card["late_error"]) < 2e-9
            if "site_queries" in card:
                assert card["site_queries"] < 1e-5


def test_all_assignments_by_inserting_one_contact_at_a_time():
    # Different recursion. At each edge make a skip or assign an
    # unoccupied date at both stations. Forget slots of finished stations.
    links = outer_net.ALL

    @cache
    def insert(i, used):
        if i == len(links):
            return 1
        a, b = links[i]
        masks = dict(used)
        later = set("".join(links[i + 1 :]))

        def update(bit):
            return tuple(
                sorted(
                    (s, masks.get(s, 0) | (bit if s in (a, b) else 0)) for s in later
                )
            )

        busy = masks.get(a, 0) | masks.get(b, 0)
        return insert(i + 1, update(0)) + sum(
            insert(i + 1, update(1 << k)) for k in range(5) if not busy & (1 << k)
        )

    assert insert(0, ()) == outer_net.assignments() == 1746566
    all_visible = list(outer_net.layer())
    assert len(all_visible) == len(set(all_visible)) == 16916
    assert sum(echo.schedules().values()) == 22080
    assert len(echo.schedules()) == 3834


def test_reversed_clock_and_flat_response():
    lab = read("outer_returns")["surveys"]["W"]
    marks = lab["reports"][0]["marks"]
    for row in ([marks[0], marks[2], marks[1]], [marks[0]] * 3):
        with pytest.raises(ValueError, match="mark|window"):
            echo.elapsed(lab["standard"], row)
    with pytest.raises(ValueError, match="inverse"):
        echo.fit(np.zeros((26, 17), dtype=object), np.zeros(26, dtype=object))
    with pytest.raises(ValueError):
        echo.raw_counts([echo.SHOTS + 1])


def test_exact_exclusion_retains_unresolved_alternatives():
    # A nonzero residual alone must not exclude a hypothesis. One count
    # past the integer threshold suffices for an exactly orthogonal row.
    blank = np.zeros((1, 2, 1), dtype=object)
    cutoff = (110 * echo.DEN) // 10**9
    for n, keep in [
        (0, True),
        (cutoff, True),
        (cutoff + 1, False),
        (-cutoff - 1, False),
    ]:
        assert echo.reject(blank, np.array([n, 0], object), 110)[0].item() is keep
    assert echo.reject(
        np.array([[[echo.DEN], [0]]], object), np.array([-echo.DEN, 0], object)
    )[0].item()


def test_extra_link_cannot_use_the_wrong_route():
    raw = read("outer_returns")
    pilot = read("outer_shortcut")
    for h in "PW":
        reply = raw["surveys"][h]
        shortcut = pilot["held_after_transfer"][h]
        assert (
            max(
                abs(
                    echo.raw_counts(shortcut)[-1]
                    - echo.raw_counts(reply["pilots"]["T"])[-1]
                )
            )
            > 10**10
        )
        prior = read("outer_net")["surveys"][h][0]
        v = tuple(prior["visits"].get(e, 0) for e in outer_net.ALL)
        assert outer_net.silent(v) == ("YT", [1, 2, 3])
        assert prior["least_rejected"] > 150e-9
        trials = read("outer_visit")["survey"][0]["blind"]
        found = [outer_follow.read(reply, shortcut, prior, item[h]) for item in trials]
        assert sorted(q["extra"] for q in found) == [0, 1, 2, 3]
        assert all(0.49 < q["cross_YT"] < 0.5 for q in found if q["extra"])


def test_independent_errors_include_the_reference_and_reject_disagreement():
    axes = read("local_axes")
    controls = read("local_axes.checks")
    gram, steps, _ = outer_agreement.calibration(axes, controls)
    reports = read("outer_echo")["surveys"]
    q = read("outer_agreement")
    direct = read("outer_check")["passages"]
    for i, sol in enumerate(q["releases"]):
        for k, (lo, hi) in sol["transfers"].items():
            assert lo < direct[i]["crossed"][k] < hi
        for s, (lo, hi) in sol["cuts"][-1]["mass_intervals"].items():
            assert lo < direct[i]["mass"][s] < hi
        for cut in sol["cuts"]:
            use = [e for e in echo.EDGES if reports["P"][i]["visits"][e] == cut["step"]]
            v = sum(direct[i]["crossed"][e] * steps[echo.EDGES.index(e)] for e in use)
            assert cut["mean_bearing_sine_error"] < 0.006
            for h, metrics in cut["clock_units"].items():
                for unit in reports[h][i]["clock"]["duration"]:
                    dv = v / unit - metrics["mean_velocity_word"]
                    assert dv @ gram @ dv < metrics["mean_velocity_error"] ** 2
    bad = deepcopy(reports["W"][0])
    bad["crossed"]["XT"] += 0.001
    with pytest.raises(ValueError, match="positive transfer"):
        outer_agreement.shared([reports["P"][0], bad], steps, gram)
    home = controls["labs"]["P"]["direct_angles"]["home_gram"]
    home[0][1] *= -1
    with pytest.raises(ValueError, match="arrival angles"):
        outer_agreement.calibration(axes, controls)


def test_speed_control_survives_clock_and_calibration_errors():
    a, b = read("outer_agreement")["releases"]
    for h in "PW":
        for index in (3, 4):
            assert (
                a["cuts"][index]["clock_units"][h]["mean_speed"][1]
                < b["cuts"][index]["clock_units"][h]["mean_speed"][0]
            )
        assert a["transfers"]["XT"][0] < b["transfers"]["XT"][1]
        assert b["transfers"]["XT"][0] < a["transfers"]["XT"][1]
    assert len(read("outer_agreement")["squares"]) == 36
