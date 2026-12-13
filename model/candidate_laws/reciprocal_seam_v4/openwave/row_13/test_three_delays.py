"""Full spectral interval control on the source and on two appointments."""

import json
from pathlib import Path

import numpy as np

from . import three_delays as t
from .test_spare_rank import effect

D = json.loads(Path(t.__file__).with_suffix(".json").read_bytes())
A = {key: np.array([effect(row[key]) for row in D["stops"]]) for key in D["stops"][0]}


def test_records():
    t.verify(t.read(), D)
    assert D["unit"] == 10**9 and D["delays"] == [0, 9, 12]
    for row, stop in zip(t.f.panels(), D["stops"], strict=True):
        for key in ("N", "P", "N_core", "N_shell", "P_core"):
            assert np.linalg.norm(row[key] - effect(stop[key])) < 1e-8


def test_shared_settings():
    def least(x):
        return np.linalg.eigvalsh(x).min()

    def clock(delays):
        z = np.exp(1j * np.asarray(D["angle"]) / D["unit"])
        return np.mean(
            (z.conj()[:, None] * z[None, :]) ** np.array(delays)[:, None, None], axis=0
        )

    n, p = [A[k] - 0.5 * A["bare_" + k] for k in "NP"]
    assert least(n + p) > 0.00465
    assert least(n) > 0.00112 and least(p) < -0.00273
    assert least(clock([0, 3]) * n) > 0.00310
    assert least(clock([0, 3]) * p) > 0.0003
    three = clock(D["delays"])
    assert least(three * n) > 0.0108 and least(three * p) > 0.00250
    assert least(three * (A["N_core"] - 0.01 * A["N"])) > 0.00053
    assert least(three * (-A["N_shell"] - 0.005 * A["N"])) > 0.00236
    assert least(three * (A["P_core"] - 0.04 * A["P"])) > 0.00004


def test_two_even_if_probabilities_and_angles_are_arbitrary():
    scores = np.stack([A["N_core"], -A["N_shell"]], axis=1)
    counts = t.two_delay_cover(scores.reshape(-1, 4, 4))
    assert counts[0][0] == 1 and counts[-1][1] == 0
    for x, y in zip(counts, counts[1:]):
        assert y[0] == 16 * x[1]
