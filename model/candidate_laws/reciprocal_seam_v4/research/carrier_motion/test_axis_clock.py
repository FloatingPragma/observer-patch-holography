"""Check the blind clocks against hidden labels and exact guide evolution."""

import json
from copy import deepcopy
from itertools import pairwise, permutations
from math import pi

import numpy as np
import pytest
from scipy.linalg import expm

from . import axis_clock as ax
from . import end_records as apparatus

PILOT = json.loads(ax.h.INPUT.read_bytes())
RAW = json.loads(ax.COUNTS.read_bytes())
OUT = json.loads((ax.reg.HERE / "axis_clock.json").read_bytes())


def test_replay():
    assert ax.make() == OUT
    assert (
        OUT["source"]["manifest_sha256"]
        == "1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594"
    )
    for h, y in OUT["receivers"].items():
        assert {int(k): n for k, n in y["marks"].items()} == apparatus.NAMES[int(h)]
        assert y["third_mismatch_floor"] > 0.241
        assert y["nearest_wrong_single"] > 0.0625
        assert y["wrong_sign_gap"] > 0.0472
        assert max(v[1] for v in y["phase"].values()) < 0.0231
        assert y["radius"] < 2.06e-10
        assert OUT["field"][h]["rate"] == 4
        assert [v["cycles_from_release"] for v in y["held"]] == [25, 27, 28]
        assert all(
            v["residual"] < 0.000488 < v["allowance"] < 0.001709 for v in y["held"]
        )


def test_coefficient_and_duration():
    # Open the generator only here and use its direct exponential.
    _sec, idx, U = apparatus.apparatus()
    U = U[np.ix_(idx, idx)]
    z, V = np.linalg.eig(U)
    rel = np.argsort(-(abs(V[ax.START]) ** 2))
    i, j = rel[:2]
    interval = np.angle(z[i] / z[j]) / np.log(abs(V[ax.START, i] / V[ax.START, j]) ** 2)
    for y in OUT["receivers"].values():
        assert abs(y["exchange"] - pi / 4) < y["radius"]
        assert abs(y["electric"] - 1 / 108) < y["radius"]
        assert y["per_local_cycle"][0] < interval < y["per_local_cycle"][1]
        for k, n in y["marks"].items():
            a, b = y["paired_times"][k]
            assert a <= interval * n <= b
        v, _ = ax.operation(y["order"], [y["exchange"], y["electric"]])
        phase = np.vdot(v, U)
        assert np.linalg.norm(U - v * (phase / abs(phase)), ord=2) < y["unitary_error"]


def test_all_itineraries():
    sec, _, _ = apparatus.apparatus()
    mat = [expm(-1j * sec._generator([3 - i])) for i in range(4)]
    for order in permutations(range(4)):
        v = sec.launch()
        probs = []
        for _ in range(4):
            for j in order:
                v = mat[j] @ v
            probs.append((abs(v) ** 2) @ apparatus.selections(sec, 153).T)
        ranks = [order.index(i) for i in range(4)]
        first = 1 + sum(a > b for a, b in pairwise(ranks))
        floor = (4 * (1 - probs[0][2]) / pi**2) ** 4
        assert probs[first - 1][1] > floor
        assert all(x[1] < 1e-15 for x in probs[: first - 1])


def test_anonymous_private_names():
    for j, name in [(0, "152"), (4, "153")]:
        raw = RAW["counts"][name]
        hidden = {k: "YXKZ"[i] for i, k in enumerate(reversed(raw))}
        shuffled = {hidden[k]: raw[k] for k in reversed(raw)}
        y = ax.panel(
            j, PILOT["homes"][name], PILOT["scale"], shuffled, RAW["copies_per_setting"]
        )
        assert y["codes"] == [hidden[x] for x in OUT["receivers"][name]["codes"]]


def test_misaligned_pairs_and_missing_data():
    a = deepcopy(RAW["counts"]["152"])
    a["16"][ax.SINGLE :], a["85"][ax.SINGLE :] = (
        a["85"][ax.SINGLE :],
        a["16"][ax.SINGLE :],
    )

    def compare():
        ax.panel(0, PILOT["homes"]["152"], PILOT["scale"], a, RAW["copies_per_setting"])

    with pytest.raises(ValueError, match="Clock disagreement"):
        compare()
    a["0"][0] += 1
    with pytest.raises(ValueError, match="Missing outcomes"):
        compare()


def test_lost_phase_and_order():
    p = PILOT["homes"]["152"]
    a = np.array(p["marks"]["0"][:15]) / PILOT["scale"]
    controls = np.array(p["phase_controls"]) / PILOT["scale"]
    with pytest.raises(ValueError, match="Pulse contrast"):
        ax.bounds(0, a, np.stack([controls[1]] * 2))
    a[5] = 0
    with pytest.raises(ValueError, match="end traversal"):
        ax.rank_word(0, a)


def test_late_trit_is_independent():
    raw = deepcopy(RAW["counts"]["153"])
    last = slice(ax.SINGLE - 3, ax.SINGLE)
    raw["45"][last] = raw["45"][last][::-1]
    with pytest.raises(ValueError, match="Held late trit"):
        ax.panel(
            4, PILOT["homes"]["153"], PILOT["scale"], raw, RAW["copies_per_setting"]
        )
