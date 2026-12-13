"""Check price classification independently and compare with the original instruments."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ... import cell
from ...dynamics import RATE
from ...runner import check
from ..continuous_repair.ordered import propagate
from ..tie_code.study import signed
from . import bound, cut, gauge, nine, pair


def replay(module):
    data = module.read()
    check(data, json.loads(Path(module.__file__).with_suffix(".json").read_text()))
    return data


def test_no_sign_choice_alone():
    r = replay(pair)
    s, v = pair.source()
    k, d = pair.model(s, 1, "electric")
    np.testing.assert_allclose(k + d, s.hamiltonian, atol=1e-13)
    direct = expm(-1j * 22 * s.hamiltonian) @ v[:, 0]
    flip = [s.words.index(tuple(9 - x if x else 0 for x in w)) for w in s.words]
    np.testing.assert_allclose(
        r["fixed"]["electric"]["whole"][6]["odd"],
        np.linalg.norm(direct - direct[flip]) ** 2 / 4,
        atol=1e-12,
    )
    for name in nine.SIGNS:
        assert r["fixed"]["electric"][name][-1]["odd"] < 0.7
        for price in ("mean", "residue"):
            for x in r["fixed"][price][name]:
                np.testing.assert_allclose(
                    [x["odd"], x["flipped"], x["copied"]], [1, 0, 0.5], atol=2e-12
                )
    assert r["probes"][4]["measured_loss"][0] > 0
    assert max(r["probes"][5]["measured_loss"]) < 1e-24


def test_colour_projection():
    # Contract the original 3,888 terms with a full-swap comparison.
    words, f, g, v, report, _ = nine.setup()
    _, _, adj = nine.colours()
    for sign in (-1, 0, 1):
        k = nine.kinetic(words, adj, sign)
        w = (k @ v / RATE).reshape(-1, 5)
        bad = []
        for pattern in words:
            seq = [x for x in pattern if x]
            bad.append(any(sum(t > 3 for t in seq[j : j + 3]) != 1 for j in (0, 3, 6)))
        assert abs(np.linalg.norm(w[bad]) ** 2 - 8 * sign**2 / 9) < 1e-11
        weights = signed(False)
        expected = 0
        for seq, a in weights.items():
            expected += a * a
            for j in range(8):
                y = seq[:j] + (seq[j + 1], seq[j]) + seq[j + 2 :]
                expected += abs(sign) * a * a - sign * a * weights.get(y, 0)
        assert abs(v @ w.ravel() - expected / 7776) < 1e-11
    np.testing.assert_allclose(report @ report.T, np.eye(30), rtol=0, atol=1e-12)


def test_calibrated_observations():
    data = replay(nine)
    assert data["all_words"] == 226800
    for name, r in data["cases"].items():
        assert (
            abs(r["electric_P"]["full_mean"] - r["electric_N"]["full_mean"] - 22 / 108)
            < 1e-11
        )
        assert abs(r["mean_P"]["full_mean"] - r["mean_N"]["full_mean"]) < 1e-11
        if name != "quiet":
            assert r["electric_N"]["records"][1]["three_signs"] < 0.35
    quiet = data["cases"]["quiet"]
    for p, species in enumerate(("N", "P")):
        for r, expected in zip(
            quiet["electric_" + species]["records"],
            propagate(p, stops=nine.STOPS),
            strict=True,
        ):
            assert abs(r["three_signs"] - expected["alternating"]) < 1e-10
            assert abs(r["core_e"] - expected["mean_core"]) < 1e-10
        for r in quiet["residue_" + species]["records"]:
            assert abs(r["three_signs"] - 1) < 1e-10


def test_prices_by_matrix_rank():
    # Compare the actual nine-link costs for each of the ten vacancy placements,
    # instead of identifying equal single cuts in the graph.
    result = replay(cut)
    pieces = result["opposite_representatives"]
    ids = {tuple(x): i for i, x in enumerate(y for block in pieces for y in block)}
    rows = []
    energy = []
    for p in (0, 1):
        labels = [w for w in nine.patterns(p)]
        for g in range(3):
            candidates = [w for w in labels if w.index(4 + p) // 3 == g]
            costs = []
            for w in candidates:
                x = np.array([ids[a] for a in cut.readings(w)])
                costs.append(
                    np.bincount(x[1:-1], minlength=17) + np.eye(17, dtype=int)[x]
                )
            rows.extend(np.concatenate([y - costs[0] for y in costs[1:]]))
            energy.extend(costs)
    assert np.linalg.matrix_rank(rows) == 14
    for block in pieces:
        indicator = np.zeros(17)
        indicator[[ids[tuple(x)] for x in block]] = 1
        assert not np.any(rows @ indicator)
        assert np.all(energy @ indicator == energy[0] @ indicator)
    assert result["forbidden_weight"] == [6912, 6912]


def test_common_threshold_and_ports():
    b = replay(bound)
    assert b["free_at_least"] > b["joined_at_most"] + 0.036
    assert b["shifted_at_least"] > b["free_at_least"]
    assert b["span96_through32_at_least"] > 0.05
    g = replay(gauge)
    np.testing.assert_allclose(
        gauge.travel("electric"), cell.route(2), rtol=0, atol=1e-12
    )
    for case in g["cases"].values():
        assert case["checked"] == 904320 and case["filtered_rank"][-1] == 12
        assert abs(case["success"] + case["refused"] + case["failure"] - 1) < 1e-11
    assert np.ptp(g["cases"]["residue"]["arrive"]) < 1e-12
