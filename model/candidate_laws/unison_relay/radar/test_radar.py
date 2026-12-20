"""Sender-only scoring and post-score checks of all delivered radar draws."""

import json
from math import log

import numpy as np

from ...unison_loom import balance
from ...unison_reply import front
from ..echo.test_echo import compare
from ..exchange import depth
from ..exchange.test_exchange import raw
from . import read, runs


def test_radar_readout():
    r = read.report()
    compare(r, json.loads((runs.HERE / "read.json").read_bytes()))
    assert r["runs"] == r["unique"] == 327
    assert (r["seals"], r["writes"]) == (6540, 14190)
    assert r["max_error"] < 1e-8
    assert min(r["log_vs"].values()) > log(100)
    for key, hits in (("known_gate", 144), ("unknown_gate", 94)):
        assert r[key]["n"] == 192 and r[key]["correct"] == hits
        assert 0 < r[key]["tail"] < 0.01
    for site, lag in ((4, 1), (14, 2), (11, 3)):
        panel = [c for c in r["controls"] if c["site"] == site]
        assert len(panel) == 15
        assert all(c["first"] - c["opportunity"] == lag for c in panel)
        assert all(c["largest_prior"] < 1e-8 < abs(c["shift"]) for c in panel)
        selected = {(c["opportunity"], c["sign"]): c["choice"] for c in panel}
        changes = [g for g in range(2, 7) if selected[g, 1] != selected[g, -1]]
        assert changes == list(range(2 + lag, 7))


def test_only_the_sender_panel_enters_local():
    # Redact all other channels, including the responder's closing readings.
    _, (_, tape, _) = next(runs.load())
    panel = {k: np.full_like(tape[k], np.nan) for k in ("lo", "hi", "rate", "close")}
    for k, span in (
        ("lo", slice(2, 37)),
        ("hi", slice(2, 37)),
        ("close", slice(1, 36)),
    ):
        panel[k][span, [0, 1, 5]] = tape[k][span, [0, 1, 5]]
    for j in (1, 3):
        panel["rate"][1:36, [0, 5, 1], j] = tape["rate"][1:36, [0, 5, 1], j]
    np.testing.assert_array_equal(read.local(panel), read.local(tape))


def _contrasts(openings, d, site, sink, gate, a, b, mode):
    # Compare signs in each home's outward orientation. All untouched edges
    # and all draws from write 37 onward must retain the raw signed contrast.
    delta = openings[:, 0] - openings[:, 1]
    signs = np.sign(delta)
    for e in np.flatnonzero(d[sink]):
        signs[:36, e] = -d[sink, e]
    for e in np.flatnonzero(d[site]):
        signs[:gate, e] = d[site, e]
    for e, option in ((a, "A"), (b, "B")):
        if mode in ("both", option):
            signs[gate - 1, e] = -d[site, e]
        (peer,) = np.flatnonzero(d[:, e] == -d[site, e])
        for other in np.flatnonzero(d[peer]):
            first = gate if other == e else gate - 1
            signs[first:36, other] = d[peer, other]
    delta[0] = 2 * np.pi * np.sqrt(12)
    return signs * abs(delta)


def test_delivered_inputs_after_scoring():
    # Recover the innovations from the delivered gains and the independent
    # central recurrence. No call to the simulator's conditional draw routine.
    for case, (key, (i, t, hand)) in zip(runs.cases(), runs.load(), strict=True):
        name, n, site, gate, sign, mode = case
        assert key == name
        assert len(hand) > 36 and i["stop_flags"][-1] == 0
        assert i["ballots"][1:3] == [19, 18]
        sink, a, b = {4: (14, 3, 4), 14: (4, 16, 17), 11: (19, 9, 10)}[site]
        loads = np.ones(20, int)
        loads[[1, 2, site, sink]] += [-sign, sign, 1, -1]
        np.testing.assert_array_equal(i["initial_loads"], loads)

        rng = np.random.default_rng([202612210, n, 1])
        openings, rings, closing = map(
            np.asarray, zip(*(raw(rng) for _ in hand), strict=True)
        )
        d = balance.design(i)[0]
        delta = _contrasts(openings, d, site, sink, gate, a, b, mode)
        np.testing.assert_allclose(t["lo"] - t["hi"], delta, atol=1e-11, rtol=0)
        closing[gate - 2, [a, b]] = [0, 0.001 * d[site, b]]

        c = balance.loops(i, d)
        gains = front._gains(front.field.layout(i), front._words(i), t["lab"])
        field = np.zeros((len(hand) + 1, 30))
        phase = np.zeros_like(rings[:, :, 0])
        for k, gain in enumerate(gains):
            if k:
                phase[k] = phase[k - 1] + field[k] @ c / 3
            field[k + 1] = field[k] + gain - c @ depth.force(phase[k])
        rates = np.stack(
            (
                3 * np.cos(phase / 3),
                3 * np.sin(phase / 3),
                2 * np.cos(phase / 2),
                -2 * np.sin(phase / 2),
            ),
            axis=-1,
        )
        np.testing.assert_allclose(
            (t["lo"] + t["hi"]) / 2 - field[:-1],
            openings.mean(axis=1),
            atol=1e-10,
            rtol=0,
        )
        np.testing.assert_allclose(t["rate"] - rates, rings, atol=1e-10, rtol=0)
        np.testing.assert_allclose(t["close"] - field[1:], closing, atol=1e-10, rtol=0)
