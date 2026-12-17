"""Sharp-probability controls for the return witness."""

import json

import numpy as np
import pytest
from model.candidate_laws.reciprocal_seam_v5.research.holography.common.lapse.witness import (
    clocks as c,
)
from scipy.linalg import expm


# Keys of the receipt that do not depend on the drawn counts.
INPUTS = ("manifest", "catalogue", "archive", "sites", "calibration", "seed", "samples", "list_degrees", "area_sha256")


@pytest.fixture(scope="module")
def data():
    """A fresh run on the receipt's inputs.

    The multinomial draws read transition probabilities whose last bits depend on the processor's
    floating-point kernels, so the drawn counts of witness.json repeat exactly only on the kind of machine
    that wrote it. The inputs repeat everywhere, and the tests below check the fresh readings against their
    thresholds.
    """
    r = c.result()
    saved = json.loads((c.HERE / "witness.json").read_text())
    assert {k: r[k] for k in INPUTS} == {k: saved[k] for k in INPUTS}
    return r


def test_two_changes(data):
    assert (
        data["manifest"]
        == "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
    )
    assert data["contexts"]["pairs"] == 98
    assert data["union_risk"] < 1.3e-10
    for key, threshold in (("J", 0.00035), ("B", 0.0026)):
        source = data["checks"][key]["340"]
        assert source["commutation"]["4"]["exclusion_lower"] > threshold
        assert source["commutation"]["0"]["exclusion_lower"] <= 0
        assert source["opposite_charge_lower"] > 0.0037
    for q in data["area_prediction"]:
        assert q["forecast"][0] < q["held_difference"] < q["forecast"][1]


def test_common_retiming_can_change_rates(data):
    for key in c.ABC:
        for panel in data["reference_wait"][key].values():
            assert panel["exclusion_lower"] < 0
    assert data["reference_wait"]["J"]["4"]["difference_lower"] > 0.01


def slow_layers(reg, field, j):
    """Perturb only the durations of layers three and five at the reference field."""
    keys = reg["trees"][0]
    sites = reg["sites"]
    edges = [tuple(sites.index(x) for x in reg["order"][k][1:]) for k in keys]
    tag, bg = c.survey.LABELS[j]
    w = [bg] * len(sites)
    w[sites.index(1118)] = tag
    sector = c.survey.native.law.Sector(
        edges, dict(enumerate(w)), [field[k] for k in keys]
    )
    idx = np.argsort([word.index(tag) for word in sector.words])
    u = np.eye(len(sites))
    for dt, layer in zip((1.0, 1.0, 0.9, 1.0, 0.9), sector.layers, strict=True):
        u = expm(-1j * dt * sector._generator(layer))[idx][:, idx] @ u
    return abs(u) ** 2


def test_separate_pulses_are_not_an_autonomous_return():
    reg, words, _ = c.survey.opening()
    f = words[347]
    minus, plus = [slow_layers(reg, f, j) for j in (-4, 4)]
    base = c.transition(reg, f, 4)
    for k in c.ABC:
        x, y, z = c.indices(reg, k)
        assert abs(minus[y, x] - plus[y, x]) < 1e-12
        assert abs(base[y, x] - plus[y, x]) > 0.02
        assert abs(base[z, y] * plus[y, x] - base[y, x] * plus[z, y]) > 0.01
        assert np.flatnonzero(plus[z, :] * base[:, x]).tolist() == [y]
        assert np.flatnonzero(base[z, :] * plus[:, x]).tolist() == [y]


def test_power_averages_have_no_witness():
    reg, words, _ = c.survey.opening()
    u = c.survey.transfer(reg, words[347], 4)
    p = sum(abs(np.linalg.matrix_power(u, n)) ** 2 / 3 for n in (0, 1, 2))
    q = sum(abs(np.linalg.matrix_power(u, n)) ** 2 / 3 for n in (1, 7, 13))
    for key in c.ABC:
        x, y, z = c.indices(reg, key)
        a = np.sqrt(p[:, x] * q[z, :])
        b = np.sqrt(q[:, x] * p[z, :])
        assert abs(a[y] - b[y]) <= np.delete(a + b, y).sum() + 1e-13


def test_blind_minus_is_a_one_turn_statement():
    reg, words, _ = c.survey.opening()
    a, b = [c.survey.transfer(reg, words[i], -4) for i in (347, 346)]
    assert np.max(abs(abs(a) ** 2 - abs(b) ** 2)) < 1e-13
    assert np.max(abs(abs(a @ a) ** 2 - abs(b @ b) ** 2)) > 1e-4
