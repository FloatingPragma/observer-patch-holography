"""Independent route counts, held phases and false signals on the charged guide."""

import json

import numpy as np

from . import phase_flight as f

DATA = json.loads(f.OUT.read_bytes())


def test_repeat_and_launch_clocks():
    new = f.read()
    for arm in ("nominal", "shifted", "electric_off"):
        for fresh, old in zip(new.pop(arm), DATA[arm], strict=True):
            for key in ("fringe", "sharp"):
                np.testing.assert_allclose(fresh[key], old[key], rtol=0, atol=2e-13)
    assert all(v == DATA[k] for k, v in new.items())
    assert not new["tag2_max"]
    for arm in ("nominal", "shifted", "electric_off"):
        for row in DATA[arm]:
            first = np.array(row["sharp"])[:, :, 0]
            assert not first[:-1].any() and np.min(first[-1]) > 0.03


def test_paths_and_mixing():
    for arm, price in (
        ("nominal", [1, 7]),
        ("shifted", [-1, 5]),
        ("electric_off", [0, 0]),
    ):
        d = -np.array(price) / 108
        g = np.pi / 4
        h = np.hypot(g, d / 2)
        p = (g * np.sin(h) / h) ** 2
        r = (1 - p) / p
        for row in DATA[arm][:3]:
            n = row["n"]
            a = np.array(row["sharp"][-1])
            np.testing.assert_allclose(a[:, 0], p**n, rtol=0, atol=2e-13)
            z = f.extract(row["fringe"])
            short = -r * sum(np.exp(-2j * d * j) for j in range(1, n))
            wide = {2: 0 * r, 3: -r, 4: r * (r - 2 * np.cos(2 * d))}[n] * np.exp(
                -2j * n * d
            )
            predicted = p[:, None] ** n * np.stack([short, wide], axis=1)
            np.testing.assert_allclose(z, predicted, rtol=0, atol=2e-13)
            np.testing.assert_allclose(
                abs(z) ** 2, a[:, :1] * a[:, 1:], rtol=0, atol=2e-13
            )
            incoherent = (a[:, :1] + a[:, 1:]) / 2
            assert not f.extract(np.repeat(incoherent[:, :, None], 4, axis=-1)).any()


def test_predict_wide_increment_and_remove_nuisances():
    recoil = json.loads(f.pd.fp.OUT.read_bytes())["cases"][0]
    w = f.pd.fp.contrast(*recoil["rates"]["0125"][:2])
    for arm in ("nominal", "shifted", "electric_off"):
        a, b, c, _ = [frame["fringe"] for frame in DATA[arm]]
        short = f.step(a, b)[:, 0]
        delta = f.step(b, c)
        np.testing.assert_allclose(delta, short[:, None] * [1, 2], atol=3e-12, rtol=0)
        assert (
            abs(short[1] - short[0] - (0 if arm == "electric_off" else w / 6)) < 1e-10
        )
        # Separate source phase offsets for the four launches. The two
        # receivers also have different gains and backgrounds.
        phase = np.exp(1j * np.array([[0.37, -2.1], [2.95, 1.3]]))

        def offset(records):
            z = phase * f.extract(records)
            return (
                np.mean(records, axis=-1, keepdims=True)
                + (z[:, :, None] * [1, -1, 1j, -1j]).real
            )

        observed = f.step(0.11 + 0.39 * offset(b), 0.05 + 0.8 * offset(c))
        np.testing.assert_allclose(observed, delta, atol=3e-12, rtol=0)
        assert min(np.min(abs(f.extract(e))) for e in (b, c)) > 0.06
    assert 4 * np.arcsin(np.sqrt(2) * 1e-5 / 0.06) < 0.001


def test_encounter_at_the_next_receiver():
    for arm in ("nominal", "electric_off"):
        c, d = DATA[arm][2:]
        p = np.array(d["sharp"][-1])[1]
        purity = abs(f.extract(d["fringe"])[1]) ** 2 / (p[0] * p[1:])
        assert 0.992 < purity[0] < 0.993
        assert 0.0108 < purity[1] < 0.011 if arm == "nominal" else purity[1] == 0
        apparent = np.diff(f.step(c["fringe"], d["fringe"])[:, 0]).item()
        if arm == "nominal":
            assert 0.06829 < apparent < 0.06831
        else:
            assert 0.01587 < apparent < 0.01588
