"""Read the deposited counts independently of the simulator."""

import numpy as np
from itertools import product
from .transfer import HERE, read, run, dumps, ids, sources, replay


def test_source_and_timings():
    data = read(HERE / "receipt.json")
    s, t, u, r = sources()
    prob, echo = replay(s, t, r)
    # First arrival must take GA and AJ and stay put on AB.
    g = np.pi / 4

    def jump(d):
        w = np.hypot(g, d / 2)
        return (g * np.sin(w) / w) ** 2

    p = jump(1 / 108)
    assert max(prob[0, :6, 7]) == 0
    assert abs(prob[0, 6, 7] - p * p * (1 - p)) < 1e-13
    assert abs(echo - p**4 * (1 - p)) < 1e-13
    assert data["message"]["relay_zero_two_three"] == [[0] * 5 + [v] for v in [0, 2, 3]]
    assert data["message"]["probes"][0]["hit0_hit1_quietCorrect_quietWrong"][:2] == [
        0,
        0,
    ]


def test_only_inboxes():
    d = read(HERE / "receipt.json")
    tr = d["transfer"]
    m = np.array(tr["training"])
    # Include quiet as an explicit fourth outcome in a square calibration.
    w = np.linalg.solve(m.T, np.array(tr["received"]).T).T
    assert np.array_equal(np.sign(w[:, 1:] - 0.25), list(product([-1, 1], repeat=3)))
    assert np.max(abs(w - tr["decoded"])) < 1e-9
    s, t, u, r = sources()
    y, _ = replay(s, t, r)
    prediction = w @ y[ids("ABCK"), 30]
    for k, reading in d["exterior"].items():
        order = np.argsort(np.array(t["panels"][k]["held"])[:, 2])
        assert (
            np.max(
                abs(prediction[:, order] - np.array(reading["counts"]) / d["copies"])
            )
            < 0.00028
        )
    assert tr["sigma3"] > 9 * tr["noise_norm"] > tr["sham_sigma3"]


def test_current_sector():
    # Compare reproducible physical forecasts, independent of multinomial
    # implementation details in different versions of NumPy.
    a = read(HERE / "receipt.json")
    b = run()
    assert a["transfer"]["signs"] == b["transfer"]["signs"].tolist()
    assert a["gram"] == __import__("json").loads(dumps(b))["gram"]
