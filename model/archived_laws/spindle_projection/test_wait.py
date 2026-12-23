"""Check later sweeps against the native polynomial and a direct product."""

import numpy as np
from model.candidate_laws.unison_spindle.separated_charge import measure
from . import wait, travel as t, scores


def test_native_wait():
    _, info, tape, s, _ = next(measure.matched(measure.archives()))
    d = tape["lo"] - tape["hi"]
    data = t.clock.design(info, d[:52], s[:52], native=True)
    routes = wait.histories(info, tape, s)
    pieces, unread = wait.pairs(routes, s)
    rows = scores.combined(pieces)
    assert len(rows["start"]) + unread == int(((routes[0].hops > 0) & (s[0] > 0)).sum())
    assert len(set(rows["start"])) == len(rows["start"])
    for h in (0.0, 0.17, 1 / 3, 0.67):
        ray = wait.back(rows, h, "spindle")
        word = t.resolve(t.BASE) @ np.exp(-1j * t.OMEGA["spindle"] * h)
        p = abs(ray.conj() @ word) ** 2
        expected = []
        for k, r in enumerate(routes[1:], start=1):
            selected = rows["start"][rows["age"] == k]
            end = np.flatnonzero(np.isin(r.origin, selected))
            match = data[(data["write"] == k + 1) & np.isin(data["receiver"], end)]
            np.testing.assert_array_equal(match["receiver"], end)
            if len(match):
                chance = t.clock.chance(
                    match, h * np.pi / 2, h * np.pi / 2 * t.clock.RHO
                )
                expected.extend(np.where(match["plus"], chance, 1 - chance))
        np.testing.assert_allclose(p, expected, rtol=0, atol=2e-12)


def test_unknown_output():
    rng = np.random.default_rng(349)
    n = 256

    def unit(shape):
        z = rng.normal(size=shape) + 1j * rng.normal(size=shape)
        return z / np.linalg.norm(z, axis=-1, keepdims=True)

    parity = np.arange(n) % 2
    q = unit((n, 5))
    v = unit((2, 5))[parity]
    p = abs((q.conj() * v).sum(axis=1)) ** 2
    control = wait.exclusion(q, p, np.zeros(n), parity, np.zeros(n))
    assert abs(control["upper"]) < 1e-10
    other = wait.exclusion(q, rng.random(n), p, parity, np.zeros(n))
    assert other["observed"] <= other["upper"] + 1e-10


def test_cancellation_and_cell_bound():
    rng = np.random.default_rng(721)
    n = 90
    z = rng.normal(size=(n, 4, 5, 5)) + 1j * rng.normal(size=(n, 4, 5, 5))
    steps, _ = np.linalg.qr(z)
    d = dict(turns=steps, age=np.arange(n) % 5 + 1, q=t.rays(np.arange(n)))
    for mode in ("loom", "spindle"):
        centre = wait.back(d, 0.4, mode)
        # One later read cannot see the absorbed phase.
        np.testing.assert_array_equal(centre[::5], d["q"][::5])
        only = wait.back(d, 0.4, mode, True)
        np.testing.assert_allclose(only[1::5], centre[1::5])
        half = wait.TOP / (2 * wait.CELLS)
        for h in (0.4 - half, 0.4 + half):
            edge = wait.back(d, h, mode)

            def effect(v):
                return v[:, :, None] * v[:, None, :].conj()

            value = np.linalg.norm(effect(centre) - effect(edge), ord=2, axis=(1, 2))
            bound = (d["age"] - 1) * np.ptp(t.OMEGA[mode]) * half / 2
            assert np.all(value <= bound + 1e-12)
