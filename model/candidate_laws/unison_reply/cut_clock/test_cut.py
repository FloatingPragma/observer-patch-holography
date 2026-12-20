"""Replay restrictions, direct transport, control failures and a reset obstruction."""

import json
from math import log, pi, sqrt

import numpy as np
from scipy.linalg import expm

from ...unison_spindle import law as spindle
from .. import front
from ..crossing.test_crossing import same
from . import clock, payment, release, reserve, reset, run, score


def saved(name="score"):
    return json.loads((run.HERE / (name + ".json")).read_bytes())


def trace(setting, arm):
    """Walk one incoming hand along recorded slots. No spectral formula or answer."""
    field = front.field
    i, t, _ = arm
    mesh = field.layout(i)
    edges = {tuple(pair): edge for edge, pair in enumerate(mesh.pair)}
    w = front._words(i)
    step = expm(-1j * pi / 6 * spindle.G)
    hand = field.RESET.copy()
    hand[3:] *= 1j ** setting[-1]
    home = 1
    moves = []
    for n, lab in enumerate(t["lab"]):
        hand = step @ hand
        angle = (t["lo"][n] - t["hi"][n]) / sqrt(12)
        if n == 0:
            links = field.pulses(front.ports.H[mesh.port], angle)
            electric = np.zeros_like(links)
        slot = 0
        while slot < 3:
            other = int(lab[home, slot])
            edge = edges[tuple(sorted((home, other)))]
            sense = 1 if home < other else -1
            hand = (
                expm(1j * sense * angle[edge] * front.ports.H[mesh.port[edge]]) @ hand
            )
            code = int(w[n, home, slot])
            a, b, d = code // 27, code // 9 % 3, code // 3 % 3
            if (a + b) % 2 and a != d:
                moves.append([n + 1, home, other])
                hand = (links[edge] if sense > 0 else links[edge].conj().T) @ hand
                slot = int(np.flatnonzero(lab[other] == home)[0])
                home = other
            slot += 1
        if n == setting[1]:
            break
        assert home == 1 and w[n, 1, -1] // 3 % 3 == 0
        _, gradient = field.loops_and_gradient(mesh, links)
        gain = []
        for x, y in mesh.pair:
            code = int(w[n, x, np.flatnonzero(lab[x] == y)[0]])
            gain.append(code // 3 % 3 - code // 27)
        electric += np.array(gain)[:, None, None] * field.Y - field.H * gradient
        links = links @ field.drift(electric)
    assert home == 9 and moves == [[setting[1] + 1, 1, 2], [setting[1] + 1, 2, 9]]
    return abs(hand[0] - 1j * hand[3]) ** 2 / 2


def check_shot(setting, arm, key):
    # Audit the random draw *after* scoring. This is not an input to any prediction.
    p = trace(setting, arm)
    _, k, s, b, j = setting
    assert abs(p - clock.theory(k, s)[b, j]) < 1e-11
    h = arm[2]
    assert np.flatnonzero(h[-1]).tolist() == [1, 2, 9, 18]
    u = np.random.default_rng(key).random(np.count_nonzero(h))[-2]
    assert (u < p) == (h[-1, 9] > 0)


def test_independent_walk():
    count = 0
    for setting, trials in run.load():
        _, k, s, b, j = setting
        p = trace(setting, trials[0][2])
        for u, shot, arm in trials:
            if shot is None:
                assert (u < p) == (arm[2][-1, 9] > 0)
            else:
                check_shot(
                    setting, arm, [2021507, 20261220, (s + 1) * 8 + 4 * b + j, shot]
                )
            count += 1
    assert count == 768
    for seed, setting, arm in reserve.load():
        check_shot(setting, arm, [int(seed), 638])
        count += 1
    assert count == 816


def test_measurements():
    evidence = saved()
    same(score.report(), evidence)
    c = evidence["calibration"]
    assert c["max_miss"] < 1 / 512
    assert sum(bool(r["changed_orders"]) for r in c["outcomes"]) == 35
    assert sum(r["changed_words"] for r in c["outcomes"]) == 10
    for series in c["meters"].values():
        for r in series["paired"].values():
            assert max(r["max_error"].values()) < 1e-9
            for name in ("work_close", "work_opening"):
                assert abs(r[name] - 0.5) < 1e-9
            assert r["held_out_error"] < 1e-9
    bg = c["background"]
    assert np.all(np.abs(bg["discrepancy"]) <= bg["limit"])
    assert min(r["llr"] for r in c["fresh"]["alternatives"].values()) > log(100)
    h = evidence["reserve"]
    assert h["n"] == h["correct"]["work"] == h["correct"]["five"] == 48
    assert h["correct"]["local"] == 36
    assert h["limits"][0] < h["chi_square"] < h["limits"][1]
    alt = h["scores"]["alternatives"]
    assert alt["skip"]["llr"] < 0
    assert [k for k, r in alt.items() if r["llr"] > log(100)] == ["reverse"]


def test_windings_and_dimension():
    r = saved()["calibration"]["clock"]
    assert r["rank_matrix"] == [
        [-128, 28, 125, -72],
        [65, -114, -30, 142],
        [352, 47, -107, 39],
        [176, 309, -96, -61],
    ]
    assert np.linalg.norm(np.linalg.inv(r["rank_matrix"]), ord=np.inf) < 1 / 8
    for k, row in r["angles"].items():
        u = np.array(row["phasors"])
        z = u[..., 0] + 1j * u[..., 1]
        prediction = np.exp(
            -1j
            * (
                (int(k) + 1) * pi / 6 * clock.GAPS
                + np.arange(-1, 2)[:, None] * 5 * int(k) / 18
            )
        )
        assert np.all(abs(z - prediction) <= row["error_radii"])
        assert row["one_frequency_residual"] > sum(row["error_radii"])
        windows = score.principal(row, 48)
        assert len(windows) == 1 and len(row["angle_intervals_60"]) > 1
        a, b = windows[0]["interval"]
        assert -0.04 < a < 0 < b < 0.04
    for result in r["held_out"].values():
        assert np.all(np.array(result["miss"]) <= result["bound"])


def test_unpaid_sign():
    r = reset.report()
    same(r, saved("reset"))
    assert (r["pairs"], r["isolated"]) == (175, 121)
    cases = list(r["examples"].values())
    assert (len(cases), sum(x["q"] > 0 for x in cases)) == (18, 13)
    assert sorted(x["q"] for x in cases if x["silent"]) == [-1, 1, 1]


def test_new_wait_and_payment():
    r = saved("payment")
    same(payment.report(), r)
    assert r["original"]["matched"] and r["original"]["contrast_error"] == 0
    assert abs(r["original"]["field_contrast"] - 1 / 3) < 1e-9
    assert (r["groups"], r["matches"]) == (12, 3)
    assert max(r["max_work_error"], r["max_error"]) < 1e-9
    info = r["neutral"]
    assert info["limits"][0] < info["chi_square"] < info["limits"][1]
    assert 0 < info["interval"][0] < 1 < info["interval"][1]
    count = 0
    for seed, setting, arm in release.load():
        check_shot(setting, arm, [int(seed), 638])
        i, t, h = arm
        s = setting[2]
        item = r["rows"][seed]["arms"][str(s)]
        assert item["prediction"] == 1 + s and item["zero_current"] == 0
        assert abs(item["kinetic"] - (3 + 2 * s) / 12) < 1e-12
        assert abs(item["total"] - (sum(t["close"][-1, [0, 6, 26]]) - 1.5) / 6) < 1e-12
        count += 1
    assert count == 36
