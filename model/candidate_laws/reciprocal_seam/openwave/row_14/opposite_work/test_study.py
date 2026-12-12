"""Independent incidence solve, minimax certificates and charged controls."""

from itertools import product
import json

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_04.equal_visit import acquire
from model.candidate_laws.reciprocal_seam.openwave.row_14.opposite_work import study

REC = json.loads((study.HERE / "result.json").read_bytes())
OLD = json.loads((study.HERE.parent / "paired_mass" / "result.json").read_bytes())
UNIT = REC["unit"]


def test_receipt():
    assert study.run() == REC
    assert REC["manifest_sha256"] == OLD["manifest_sha256"] == acquire.PINS[0]


@pytest.fixture(scope="module")
def geometry():
    chart, _, _, D, _, digest = acquire.chart(1)
    assert digest == REC["archive_sha256"]
    assert list(chart.owners) == list(range(80))
    return np.linalg.pinv(D.toarray()).T, list(chart.seams)


def test_station_calibration(geometry):
    T, _ = geometry
    banks = np.zeros((80, 80))
    for i in range(80):
        banks[i, i] = -3
        for j in (1, 3, 9):
            banks[i, (i + j) % 80] = 1
    assert not np.any(banks[:, 10] * banks[:, 29])
    Y = banks @ T
    assert np.linalg.matrix_rank(banks[:-1]) == 79
    assert np.linalg.matrix_rank(banks[:-2]) == 78
    np.testing.assert_allclose(np.linalg.pinv(banks[:-1]) @ Y[:-1], T, atol=1e-12)
    np.testing.assert_allclose(-Y[:-1].sum(0), Y[-1], atol=1e-12)
    Y[0, 0] += 0.001
    assert abs((Y.sum(0))[0]) > 0.00099


def check(val, stored):
    assert abs(val - stored / UNIT) < 1e-10


def work(x):
    return np.sum(x**2, axis=-1) / 18


def test_minimax(geometry):
    T, _ = geometry
    pts = 3 * T
    idx = REC["active"]
    A = pts[idx]
    y = A[1:] - A[0]
    coeff = np.linalg.solve(y @ y.T, 9 * work(y))
    weights = np.r_[1 - sum(coeff), coeff]
    assert min(weights) > 0.005
    np.testing.assert_allclose(
        weights, np.array(REC["peak_weights"]) / UNIT, atol=1e-12
    )
    origin = weights @ A
    radii = work(pts - origin)
    np.testing.assert_allclose(radii[idx], radii.max(), atol=1e-12)
    assert max(np.delete(radii, idx)) < radii.max() - 1e-6
    check(radii.max(), REC["anchors"]["peak"]["maximum"])
    check(work(origin), REC["anchors"]["peak"]["penalty"])


@pytest.mark.parametrize("port", ["9", "7"])
def test_interaction(geometry, port):
    T, seams = geometry
    n = OLD["layouts"][port]["core"]
    b = [ij[0] for ij in OLD["cells"]]
    idx = seams.index((10, 11))
    centers = {
        "mean": np.zeros(len(seams)),
        "peak": (np.array(REC["peak_weights"]) / UNIT) @ T[REC["active"]],
        "template": T[b].mean(0),
    }
    neutral = None
    for s, label in enumerate(["neutral", "positive"]):
        words = []
        for i, j, k, m in product(range(3), repeat=4):
            w = np.ones(9)
            for t, x in enumerate([i, j, k]):
                w[3 * t + x] = -3 if (m == t) == bool(s) else 0
            words.append(w)
        words = np.array(words)
        a = words @ T[n]
        y = -words @ T[b]
        Z = work(a[:, None] + y[None, :])
        check(
            np.trace(Z) / 81,
            OLD["layouts"][port]["matched"]["corrected"][0]
            + REC["anchors"]["mean"]["layouts"][port]["positive"]["corrected"]
            if not s
            else REC["anchors"]["mean"]["layouts"][port]["positive"]["corrected"],
        )
        for key, center in centers.items():
            tab = REC["anchors"][key]["layouts"][port]
            r = tab[label]
            u = a - 3 * s * center
            v = y + 3 * s * center
            check(work(u).mean(), r["body"])
            check(work(v).mean(), r["opposite"])
            check((u * v).sum(1).mean() / 9, r["interaction"])
            check(Z.trace() / 81, r["corrected"])
            check(Z[24, 24] + Z[31, 31] - Z[24, 31] - Z[31, 24], r["rectangle"])
            np.testing.assert_allclose(
                Z - (u @ v.T) / 9 - work(v)[None, :],
                np.tile(work(u)[:, None], (1, 81)),
                atol=1e-11,
            )
            # Removing only the opponent's separate price misses this much.
            assert abs(r["rectangle"] / UNIT) > 0.1
            if not s:
                neutral = work(u).mean()
                continue
            gap = neutral - work(u).mean()
            check(gap, tab["gap"])
            for j, shot in zip((24, 31), tab["exchange"], strict=True):
                before = u[31] + v[j]
                after = before.copy()
                after[idx] += 4
                check(work(after) - work(before), shot["whole"])
                check((16 + 8 * u[31, idx]) / 18, shot["from_body"])
                check(8 * v[j, idx] / 18, shot["from_partner"])
            # Label 29 carries a lower only for the second template here.
            control = tab["inserted"]
            assert words[24][1] == 1 and words[31][1] == 0
            corrections = np.outer(words[:, 3], np.where(words[:, 1] == 0, -3, 0)) / 100
            planted = Z + corrections
            check(
                planted[31, 31] + planted[24, 24] - planted[31, 24] - planted[24, 31],
                control["rectangle"],
            )
            for i, shot in enumerate(tab["exchange"]):
                check(shot["whole"] / UNIT - i * 0.12, control["exchange"][i])
            if key == "mean":
                p = u.mean(0)
                radius = np.sqrt(tab["critical_penalty"] / UNIT)
                move = -p * radius / np.sqrt(work(p))
                assert abs(work(u - move).mean() - neutral) < 1e-10
                assert work(u - 1.01 * move).mean() > neutral
                for z in (-1 / 4, 1 / 4):
                    assert (gap - z > 0) == (z < 0)
                    assert 9 + z + 36 - z == 45
