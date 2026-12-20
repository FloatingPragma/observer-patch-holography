"""Check held-hand lineage and off-reference forecasts on the archived readings."""

import json
from pathlib import Path

import numpy as np
import pytest

from ...chime import ports, sphere
from ...unison_loom import connection
from ...unison_spindle import law as spindle
from ...unison_weave.law import setup
from . import hold


def direct(info, tape, rates):
    """Independent dense turns, upper words, spectral links and late layers."""
    cm = connection.Mesh(info)
    slot = {tuple(pair): j for j, pair in enumerate(cm.ends)}
    high = cm.ends[:, 1]
    port = setup(info)[-1]
    words = hold.front._words(info)
    rays = np.tile(hold.reader.RESET, (len(rates), 20, 1, 1)).swapaxes(-2, -1)
    phase = np.exp(-1j * np.outer(rates, np.pi / 6 * spindle.FREQUENCIES))
    step = (spindle.BASIS * phase[:, None, :]) @ spindle.BASIS.conj().T
    owner = np.arange(20)
    out = {}
    for k, lab in enumerate(tape["lab"]):
        z = (tape["lo"][k] - tape["hi"][k]) / np.sqrt(12)
        u = np.expm1(1j * z[:, None, None])
        turns = np.eye(5) + u * ports.P[port] + u.conj() * ports.Q[port]
        if not k:
            links = turns.copy()
            electric = np.zeros_like(links)
        indices = (lab[high] == cm.ends[:, 0, None]).argmax(1)
        word = words[k, high, indices]
        gain = word // 27 - word // 3 % 3
        rays = (step[:, None] if 4 <= k < 64 else spindle.STEP) @ rays
        order = list(hold.front._contacts(lab))
        for _, i, j, _, _ in sphere._layers(order, lab.tolist(), reverse=True):
            e = np.array([slot[a, b] for a, b in zip(i, j, strict=True)])
            rays[:, i] = turns[e] @ rays[:, i]
            rays[:, j] = connection.adj(turns[e]) @ rays[:, j]
            use = gain[e] != 0
            a, b, t = i[use], j[use], links[e[use]]
            rays[:, a], rays[:, b] = connection.adj(t) @ rays[:, b], t @ rays[:, a]
            if k >= 64:
                owner[a], owner[b] = owner[b], owner[a]
        for site in np.flatnonzero(hold.flux_runs.law.trigger(words[k])):
            if k >= 64 and owner[site] >= 0:
                r = rays[:, site, :, 0]
                a = r[:, 0] + (-1j if site % 2 else 1) * r[:, 3]
                out[k, site] = owner[site], abs(a) ** 2 / 2
                owner[site] = -1
            rays[:, site, :, 0] = hold.reader.RESET
        links, electric = cm.step(links, electric, gain)
    return out


def test_alternatives():
    rates = [0.0, 0.7, 0.88, 0.895, 1.0, 1.12, 1.3]
    for key, (i, t, _) in hold.flux_runs.load():
        if key not in ("0", "1", "31"):
            continue
        tape = {k: t[k] for k in ("lab", "lo", "hi")}
        got = hold.coefficients(i, tape)
        expected = direct(i, tape, rates)
        assert got.keys() == expected.keys()
        for read, (home, row) in got.items():
            assert expected[read][0] == home
            p = abs(np.exp(-1j * np.outer(rates, hold.FREQ)) @ row) ** 2
            np.testing.assert_allclose(p, expected[read][1], atol=1e-9, rtol=0)


def test_bounds():
    i, t, _ = next(hold.flux_runs.load())[1]
    rows = np.array([v for _, v in hold.coefficients(i, t).values()])
    signs = np.where(np.arange(len(rows)) % 2, 1, -1)
    grid = np.linspace(0.7, 1.3, 201)
    floor = hold.profile(rows, signs, grid)
    base = np.log(hold.likelihood(rows, signs, [1])[0]).sum()
    for f in (0, 0.35, 0.5, 0.9, 1):
        p, _ = hold.likelihood(rows, signs, grid[:-1] + np.diff(grid) * f)
        assert np.all(floor <= base - np.log(p).sum(1))


def test_results():
    results = hold.report()
    saved = json.loads(Path(__file__).with_name("hold.json").read_bytes())
    assert results["receipt"] == saved["receipt"]
    assert results["occasions"] == saved["occasions"]
    assert results["first_reads"] == 363 and results["unread"] == 277
    assert len({(k, origin) for k, origin, _, _ in results["occasions"]}) == 363
    for home, group in results["groups"].items():
        target = saved["groups"][home]
        assert group["log_ratios"] == pytest.approx(target["log_ratios"], abs=1e-8)
        assert group["retained"] == target["retained"]
        assert all(
            (x > hold.CUT) == (home == "all") for x in group["log_ratios"].values()
        )
    assert results["joint_ratio_outer"] == pytest.approx([7 / 13, 13 / 7])
    assert results["exploratory_log_ratios"] == pytest.approx(
        saved["exploratory_log_ratios"], abs=1e-8
    )
    assert max(results["exploratory_log_ratios"].values()) < hold.CUT
