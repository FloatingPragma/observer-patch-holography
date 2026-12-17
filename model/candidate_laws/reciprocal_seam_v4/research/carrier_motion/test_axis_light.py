"""Mixed observer checks with a withheld pulse and a direct field recursion."""

import json
from math import sqrt

import numpy as np
import pytest

from . import axis_light as app
from . import lap_map, lap_tapes, tap_address, turn_survey
from .test_motion import same, saved


def test_report():
    d = app.make()
    same(d, saved("axis_light"))
    assert (d["raised_ends"], d["mismatches"], len(d["active_tours"])) == (179, 25, 22)
    for r in d["observations"]:
        assert r["minimum_determinant"] > 0.00295
        assert r["field_radius"] < 0.000164
        assert abs(r["normal_prediction"] - r["152"]["material"]) < 1.3e-10
        assert abs(r["normal_prediction"] - r["153"]["stopped"]) < 1.4e-7
        for alt in ("wrong_stop", "no_reversals"):
            assert abs(r[alt] - r["normal_prediction"]) > 0.02
        y = r["withheld"]
        assert y["write"] == 430
        assert abs(y["measured"] - y["predicted_and_radius"][0]) < 2e-9
        assert abs(y["measured"] - y["planar_and_radius"][0]) > 0.1
        assert y["predicted_and_radius"][1] < 0.0025


def test_field_steps_without_temporal_fit():
    # Direct primal update of the electric links and face flux, with
    # the single held circuit opened only by the audit.
    row, links, _, c, _ = tap_address.component(2)
    reports = saved("axis_light")["observations"]
    for report in reports:
        sensor = tuple(report["receiver"])
        trial = report["withheld"]
        k = trial["launch_index"]
        pos = app.TAPS.index(sensor)
        ids, signs = lap_tapes.program(2, pos, c.shape[1])
        flux = np.zeros(c.shape[1])
        e = c[:, ids[k]].astype(float) * signs[k]
        g = 2 / (3 * np.array(row["corners"]))
        for _ in range(trial["write"]):
            flux -= c.T @ e
            e += c @ (g * flux)
        assert abs(e[links.index(sensor)] - trial["measured"]) < 5.1e-11


def test_without_a_height_map_and_the_bridge_control():
    # Use only loops to check the electric correction. The four
    # bridges cannot respond to any such correction.
    _, links, _, c, _ = tap_address.component(2)
    data = json.loads(turn_survey.DATA.read_bytes())
    tags = app.launch_tags(data)
    sigma = np.array([tags[u, v] - tags[v, u] for u, v in links])
    correction = c[:, 1:] @ np.linalg.solve(c[:, 1:].T @ c[:, 1:], c[:, 1:].T @ sigma)
    hs = app.H * (sigma - correction) / 2
    for report in saved("axis_light")["observations"]:
        k = links.index(tuple(report["receiver"]))
        assert not sigma[k]
        assert abs(hs[k] - report["normal_prediction"]) < 1.3e-10
    p = links.index((290, 291))
    assert abs(hs[p] - app.H / 2) < 1e-10 and not c[p].any()
    # Switching that flag changes a material increment but leaves every
    # circuit score unchanged.
    alternative = sigma.copy()
    alternative[p] = -alternative[p]
    assert np.array_equal(c.T @ alternative, c.T @ sigma)


def test_no_labels_in_the_inverse_or_holdout():
    raw = lap_map.samples()
    bank = raw["surveys"][1]
    sensor, other = bank["panels"]
    w, r = app.train(sensor, raw["scale"])
    rng = np.random.default_rng(248747)
    x = np.asarray(sensor["triples"])
    y = x[:, :, rng.permutation(94)] * rng.choice([-1, 1], size=94)
    v, s = app.train({"triples": y}, raw["scale"])
    assert sum(abs(w - v)) / app.Q < r["correction_bound"] + s["correction_bound"]
    with pytest.raises(ValueError, match="miss"):
        app.train({"triples": np.zeros_like(x)}, raw["scale"])
    with pytest.raises(ValueError, match="open reserve"):
        app.invert(np.ones_like(x[:, 1]), (39, 1), w, r, np.ones(94), (0.0, 0.0))
    entry = saved("axis_light")["observations"][0]["withheld"]
    replaced = np.asarray(other["triples"]).copy()
    replaced[39, 1, 1] *= -1
    with pytest.raises(ValueError, match="amplitude"):
        app.check_reserve(
            {"triples": replaced},
            raw["scale"],
            (39, 1),
            entry["predicted_and_radius"],
            entry["planar_and_radius"],
            bank["centres"],
        )


def test_raised_tips_are_not_opposites():
    data = json.loads(turn_survey.DATA.read_bytes())
    team = data["teams"]["152"]
    r = turn_survey.table(team["outcomes"])[0]
    index = {tuple(a): k for k, a in enumerate(data["arcs"])}
    base = np.linalg.cholesky(r[[index[tuple(e)] for e in team["references"]]])
    a = np.linalg.solve(base, r[index[0, 16]])
    b = np.linalg.solve(base, r[index[16, 0]])
    assert abs(a @ b + 1 / sqrt(5)) < 1e-12
    assert np.linalg.norm(a + b) > 1
