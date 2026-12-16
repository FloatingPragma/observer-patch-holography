"""Direct waiting, simultaneous current and inversion checks."""

from itertools import product
import json

from flint import arb, ctx
import numpy as np

from . import scale_action_pair as a


def test_held_pair():
    saved = json.loads(a.OUT.read_bytes())
    new = a.report()
    for name, true_xi in (("native", 0), ("control", 1 / 108)):
        case = new["cases"][name]
        assert abs(case["coefficient"] - true_xi) < 1e-12
        for f in (-1, -2):
            row = case["trials"][f]
            old = saved["cases"][name]["trials"][str(f)]
            np.testing.assert_allclose(row["forecast"], row["live"], rtol=0, atol=1e-12)
            for key in row:
                np.testing.assert_allclose(row[key], old[key], rtol=0, atol=1e-12)
            if true_xi:
                assert row["covariance"] < -9.9e-5
            else:
                sector, ids, links = a.pair(f)
                assert abs(row["covariance"]) < 1e-12
                direct = abs(sector.evolve(1)[ids]) ** 2
                np.testing.assert_allclose(
                    direct.reshape(2, 2), row["live"], rtol=0, atol=1e-12
                )
                for j in range(2):
                    sharp = np.eye(len(sector.words))[ids[j]]
                    after = sector.evolve(1, sharp)
                    assert links[4] in sector.layers[0]
                    # Sum both upper branches. The distant hop cannot affect 0–1 here.
                    assert abs(sum(abs(after[ids[2:]]) ** 2) - row["parked"][j]) < 1e-12


def test_signed_control_and_resolution():
    data = json.loads(a.OUT.read_bytes())
    g, chi = data["exchange"], data["chi"]
    eps = 1e-9
    for xi in (0, 1 / 108, -1 / 108):
        rates = np.array([a.observe(f, xi)["parked"] for f in (-1, -2)])
        for signs in product((-1, 1), repeat=6):
            obs = rates + eps * np.reshape(signs[:4], rates.shape)
            result = a.decode(
                {-1: obs[0], -2: obs[1]},
                g + 3 * eps * signs[4],
                chi + 7 * eps * signs[5],
            )
            assert abs(result - xi) < 1.2e-6
    with ctx.workprec(128):
        x = arb(".7855 +/- .0005")
        for j in range(10):
            z = arb(j) / 1000 + (arb(0).union(arb(".001")))
            w = (x * x + z).sqrt()
            p = (x * w.sin() / w) ** 2
            assert p * (1 - w * w.cos() / w.sin()) / (w * w) > arb(".16")
