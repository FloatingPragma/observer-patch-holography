"""Check the measured ranks and two independent implementations of the derivatives."""

from collections import Counter
import json
from math import cos, log, pi, sin
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import brentq

from . import eight, refresh, refresh_run, second

HERE = Path(__file__).parent


def test_local_ranks():
    book = eight.report()
    assert book == json.loads((HERE / "eight.json").read_bytes())
    for h, levels in (
        ("294", [(5, 2), (6, 3)]),
        ("295", [(5, 0), (6, 1), (12, 2), (36, 3)]),
    ):
        observed = book["local_given_outside"][h]["changes"]
        assert [(r["close"], r["result"]["rank"]) for r in observed] == levels
        for row in observed:
            m = np.array(row["result"]["histogram"])
            prob = m[:, :4] / 16
            np.testing.assert_array_equal(m[:, 4] @ prob, np.ones(4))
            assert (
                np.linalg.matrix_rank(prob[:, 1:] - prob[:, [0]])
                == row["result"]["rank"]
            )
    assert refresh.report() == json.loads((HERE / "refresh.json").read_bytes())


def test_second_local_gate_and_information():
    channels = Counter()
    for _, p in eight.packets(refresh_run.VIEW, refresh_run):
        w = p["word"][4, 213]
        local = second.read(w, p["lab"][5, 213].tolist())
        i = eight.labels(p)[0]
        assert (local is None) == (i < 4)
        if i >= 4:
            channels[i - 4, local] += 1
    table = second.report()
    assert json.loads(json.dumps(table)) == json.loads(
        (HERE / "second.json").read_bytes()
    )
    n = np.array([[channels[i, j] for j in range(4)] for i in range(4)])
    assert n.tolist() == table["counts"]
    assert n[0, 0] == 13 and n[0, 2] == 23
    p = n / n.sum(axis=1)[:, None]
    # Numerical score information for three orthogonal mixture perturbations.
    v = np.array([[1, -1, 1, -1], [1, -1, -1, 1], [1, 1, -1, -1]]) / 2
    info = (v @ p) @ np.diag(1 / p.sum(0)) @ (v @ p).T
    np.testing.assert_allclose(np.linalg.eigvalsh(info), [13 / 59, 1, 1])
    p[0] = p[2]
    assert np.linalg.matrix_rank(v @ p) == 2


@pytest.mark.parametrize("chi", [0.2, 0.4])
def test_fixed_volume(chi):
    def rim(q, t):
        return 4 * pi * (2 * q**0.5 * sin(t)) ** 2

    def volume(q, t):
        return quad(lambda a: rim(q, a) * 2 * q**0.5, 0, t)[0]

    reference = volume(0.5, chi)

    def survey(p):
        r = brentq(lambda x: volume(1 - p, x) - reference, 0, pi / 6, xtol=1e-14)
        return rim(1 - p, r)

    def entropy(p):
        return -(1 - p) * log(1 - p) - p * log(p / 4)

    def slope(f):
        h = 0.00001
        return (f(0.5 + h) - f(0.5 - h)) / (2 * h)

    config = eight.geometry(chi)
    assert config["volume"] == pytest.approx(reference)
    assert config["area"] == pytest.approx(survey(0.5))
    assert slope(survey) == pytest.approx(config["fixed_volume_slope"], abs=1e-8)
    assert -slope(entropy) / slope(survey) == pytest.approx(config["required_gain"])
    assert slope(lambda p: rim(1 - p, chi)) == pytest.approx(config["fixed_chi_slope"])
    u = np.ones(4) / 2
    # The minimum coordinate on this sphere remains positive in all directions.
    assert cos(chi) / 2 - sin(chi) * np.sqrt(3) / 2 > 0
    for v in np.eye(4) - np.outer(u, u):
        v /= np.linalg.norm(v)
        a = cos(chi) * u + sin(chi) * v
        da = cos(chi) * v - sin(chi) * u
        assert sum((a * da) ** 2 / (a**2 / 2)) == pytest.approx(2.0)
