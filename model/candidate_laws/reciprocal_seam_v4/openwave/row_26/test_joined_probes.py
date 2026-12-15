"""Independent gates, interval path comparison, and integer inverse certificate."""

from fractions import Fraction
import json

from flint import arb, acb, ctx
import numpy as np
from scipy.linalg import expm

from . import joined_probes as j
from . import probe_paths


def test_registered_order_and_direction():
    assert j.registration()[0]["H"] == 1549354375
    for c in j.PARTITIONS:
        tree, launch, _, sort = j.sector(c)
        assert tree.layers == ((0, 2), (1, 5), (3, 6), (4,))
        assert all(tree.fluxes[k] == j.FLUX for k in launch)
        words = np.array(tree.words)[sort].reshape(28, len(launch), 8)
        for a in j.LABELS:
            lower = words[:, :, tree.owners.index(j.registration()[0][a])] == 5
            assert np.all(lower == np.array([a in pair for pair in j.PAIRS])[:, None])
    # Direct exponentials for the full word basis on a single-colour arm.
    tree, *_ = j.sector((6, 0, 0))
    for m, op in zip(tree.layers, j.steps(tree), strict=True):
        dense = expm(-1j * tree._generator(m))
        np.testing.assert_allclose(
            j.apply(op, np.eye(len(dense))), dense, rtol=0, atol=3e-15
        )


def test_coefficient_bounds():
    with ctx.workprec(112):
        g = arb.pi() / 4
        for c in j.PARTITIONS:
            tree, *_ = j.sector(c)
            f = np.asarray(tree.fluxes) ** 2
            for layer, (idle, ops) in zip(tree.layers, j.steps(tree), strict=True):
                h = f.sum(axis=1) - f[:, layer].sum(axis=1)
                for cost in np.unique(h):
                    actual = acb(0, -arb(int(cost)) / 108).exp()
                    for value in np.unique(idle[h == cost]):
                        assert abs(actual - complex(value)) < 1e-14
                for k, (perm, a, b) in zip(layer, ops, strict=True):
                    e = f[:, k]
                    other = e[perm]
                    for p, q in set(zip(e, other, strict=True)):
                        mask = (e == p) & (other == q)
                        x = arb(int(p - q)) / 216
                        v = (g * g + x * x).sqrt()
                        phase = acb(0, -g - arb(int(p + q)) / 216).exp()
                        for u, z in (
                            (a, acb(v.cos(), -x * v.sin() / v)),
                            (b, acb(0, g * v.sin() / v)),
                        ):
                            for value in np.unique(u[mask]):
                                assert abs(z * phase - complex(value)) < 1e-14


def test_records_and_paths():
    data = json.loads(j.OUT.read_bytes())
    replay = j.report()
    for k in (
        "marks",
        "columns",
        "held_index",
        "holders",
        "links",
        "manifest_sha256",
        "switch_slopes",
    ):
        assert data[k] == json.loads(json.dumps(replay[k]))
    for k in ("training", "held"):
        assert np.max(abs(np.array(replay[k]) - np.array(data[k]))) <= 1
    for k in ("joint", "idle_bridge"):
        for label, values in data[k].items():
            np.testing.assert_allclose(replay[k][label], values, atol=2e-14, rtol=0)
    record = json.loads(probe_paths.OUT.read_bytes())
    for tag, old in (("C5", "C5"), ("D7", "D7"), ("CD6", "signed6")):
        values = np.array(record["signals"][old]) / record["scale"]
        np.testing.assert_allclose(
            data["joint"][tag][1:6], values[5:], atol=2e-14, rtol=0
        )
        assert abs(data["joint"][tag][0] - values[0]) < 2e-14
    for k in (8, 9):
        row = record["signals"]
        values = (np.array(row["H" + str(k)]) - np.array(row["I" + str(k)])) / record[
            "scale"
        ]
        np.testing.assert_allclose(
            data["joint"]["T" + str(k)][1:6], values[5:], atol=2e-14, rtol=0
        )
        assert abs(data["joint"]["T" + str(k)][0] - values[0]) < 2e-14
    raw = j.simulate()
    np.testing.assert_allclose(
        raw.sum(axis=1),
        np.tile([1] * 5 + [0] * 41, (j.STOPS + 1, 1)),
        atol=4e-14,
        rtol=0,
    )
    assert raw[:, :, :5].min() > -1e-14
    assert np.max(abs(j.signal(raw)[:8, :, 5:])) < 1e-14
    assert 0.0064 < data["joint"]["CD6"][-2] < 0.0065
    assert abs(data["joint"]["T8"][-2]) > 0.00049
    for k in ("C5", "D7", "T8", "T9", "CD6"):
        assert max(map(abs, data["idle_bridge"][k][-2:])) < 1e-14


def test_inverse_and_held_trial():
    # X is proposed by floating point. The proof of the residual bound uses
    # only integers, and includes a separate per-entry tolerance below.
    table = json.loads(j.OUT.read_bytes())
    imat = np.array(table["training"], dtype=object)[:, 1:]
    assert imat.shape == (41, 41) and table["unit"] == 1e-12
    a = imat.astype(float) * 1e-12
    inv = np.linalg.inv(a)
    x = np.rint(inv * 10**5).astype(np.int64).astype(object)
    gap = x @ imat - np.eye(41, dtype=int).astype(object) * 10**17
    assert (gap**2).sum() < (10**13) ** 2
    assert (x**2).sum() < (5500000 * 10**5) ** 2
    assert Fraction(1, 10000) + 5500000 * 41 * Fraction(2, 10**9) < Fraction(1, 2)
    # A held drive built from 41 components. The injected amplitudes have
    # total variation in dial units 1/16. No late calibration on that trial.
    y = np.arange(1, 42) * (-1.0) ** np.arange(41)
    y /= 16 * abs(y).sum()
    unrounded, hold = j.training(j.responses(j.simulate()))
    readings = unrounded[:, 4] + unrounded[:, 5:] @ y
    recovered = inv @ (readings - np.array(table["training"])[:, 0] * 1e-12)
    np.testing.assert_allclose(recovered, y, atol=2e-6, rtol=0)
    predicted = np.array(table["held"]) @ np.r_[1.0, recovered] * 1e-12
    assert abs(predicted - hold[4] - hold[5:] @ y) < 2e-10
    cost = np.array(table["held"])[1:] * 1e-12 @ inv
    assert np.sum(abs(cost)) < 10.1
    prices = j.switches().astype(float)
    assert np.max(abs(prices @ (recovered - y))) < 5e-9
    assert np.max(abs(prices[:, 0:8:2] @ j.nulls())) < 1e-16
    # The first two usable signs already separate all four matched cosine dials.
    four = j.signal(j.responses(j.simulate()))[8:10, :, 5:13:2].reshape(4, 4)
    assert np.linalg.svd(four, compute_uv=False)[-1] > 5.9e-5
    # One positive sign alone reads the entire B switch on the cosine plane.
    cosines = j.signal(j.responses(j.simulate()))[8, :, 5:45:2]
    p = (cosines[1] - cosines[0]) / 2
    np.testing.assert_allclose(
        400.30121538548076 * p, prices[1, :40:2], rtol=0, atol=1e-13
    )
