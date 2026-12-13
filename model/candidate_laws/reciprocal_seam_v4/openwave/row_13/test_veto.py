"""Full release replay, including both terminal receivers and independent checks."""

import json
from pathlib import Path

import numpy as np

from ...runner import check
from . import escape as e
from . import triple_charge
from . import veto
from .test_escape import colours


def record(module):
    return json.loads(Path(module.__file__).with_suffix(".json").read_bytes())


def test_early_stops():
    # Replay through the first nonzero contribution of the split. Test
    # all charge rows at once, using the sum over the sharp challenges.
    chart, blocks = veto.signals(last=12)
    for module in (veto, triple_charge):
        saved = record(module)
        assert all(saved[key] == value for key, value in chart.items())
    measured = []
    for side in (0, 1):
        b = np.column_stack(
            [
                blocks["floor" + str(k)][t][side]
                for k in range(3)
                for t in blocks["floor" + str(k)]
            ]
        )
        f = np.column_stack([blocks["F"][t][side] for t in (4, 8, 12)])
        assert not np.any(blocks["floor0"][8][side])
        u, s, _ = np.linalg.svd(b, full_matrices=False)
        assert sum(s > veto.CUT) == 40
        removed = veto.remove(u[:, :40], f)
        measured.append(
            [np.linalg.norm(x) ** 2 for x in (b, removed, blocks["higher"][12][side])]
        )
    np.testing.assert_allclose(
        measured,
        [
            [0.067366561620, 0.720793599272, 0.054085623448],
            [0.142730060005, 0.813115947523, 0.039328511715],
        ],
        atol=1e-11,
        rtol=0,
    )


def replay_both():
    # One propagation for both receivers. The deposited calculation uses
    # the same path checked by the independent mounted manifest replay.
    chart, blocks = veto.signals()
    check(veto.read_blocks(chart, blocks), record(veto))
    check(triple_charge.read_blocks(chart, blocks), record(triple_charge))


def test_terminal_patterns():
    data, spaces, ids = e.m.sector(12)
    w, _, _, cuts = data
    keep = spaces[:, 8] - spaces[:, 0] <= 9
    assert sum(keep) == 30
    q = np.array(e.m.Q)
    for k in (0, 1):
        for m in range(3):
            members = ids[keep, k, m].ravel()
            assert np.unique(members).size == 810
            code = w[members]
            occ = code[code != 0].reshape(-1, 10)
            assert np.all(occ[:, -1] == 4 + k)
            triples = occ[:, :9].reshape(-1, 3, 3)
            assert np.all((triples == 1).sum(axis=2) == 2)
            assert np.all(q[triples].sum(axis=2) == triple_charge.charges(k, m)[:3])
            assert np.all(cuts[members, -1] == 0)
    swaps, launch, det = colours()
    p = np.eye(5)
    for s in swaps[::2]:
        p = p @ ((np.eye(5) - s) / 2)
    np.testing.assert_allclose(p, np.outer(launch, launch), atol=1e-13, rtol=0)
    assert abs(det @ p @ det - 1 / 3) < 1e-13


def test_distinct_gaps():
    data, spaces, ids = e.m.sector(12)
    w, _, _, cuts = data
    _, cost, _, low = e.setup(data, spaces, ids)
    assert np.all(w[low, 5:7] == 0) and np.all(cuts[low, 5] == 0)
    assert sorted(
        [
            int(
                sum(
                    (w[:, j] == 0)
                    & (w[:, j + 1] == 0)
                    & (cuts[:, j] == 0)
                    & (cost == 12)
                )
            )
            for j in [4, 5, 6]
        ]
    ) == [12, 12, 16]
    _, _, swap = e.m.release.block(5, e.m.RATE, *data)
    assert np.all(swap[low] == np.flatnonzero(low))
    for duration in veto.STOPS:
        # Fourth matching cannot take a negative answer into the split.
        # Collapse duration 1 mod 4 to its equivalent preceding challenge.
        allowed = [j for j in range(1, duration + 1) if j % 4 != 0]
        keys = [triple_charge.age_key(duration - j) for j in allowed]
        assert len(keys) == len(set(keys)) and len(keys) <= 97


def test_36_means():
    data = record(veto)
    assert list(map(int, data["stops"])) == list(veto.STOPS)
    for t, x in data["stops"].items():
        target = 5_000_000_000 if int(t) >= 48 else 3_000_000_000
        h = e.certify(x["trillionths"], target)
        np.testing.assert_allclose(
            np.linalg.eigvalsh(h)[[0, -1]],
            [x["minimum"], x["maximum"]],
            atol=1e-11,
            rtol=0,
        )
        assert 0.00059999 < x["bell"] <= x["pass_rate"] + 1e-14
        assert x["pass_rate"] - x["bell"] < 1e-14
    for s in data["sides"]:
        assert s["operator_norm"] < 0.93 and s["right_minimum"] > 0.00070
        assert s["decoded_split_sum"] < 1e-20 and s["split_sum"] < 1e-20
        assert s["higher_split"] > 2.7e-5 and s["late_split"] > 3.8e-5
    assert veto.certificate(0.00059, 1e-6, 1e-8) > 0.00032
    assert veto.certificate(0.00059, 1e-6, 1e-6) == 0


def test_bell_bound():
    # Unknown phase and a small leakage into a different reported age.
    rng = np.random.default_rng(1304)
    for k in range(30):
        q = np.eye(12, 6, dtype=complex)
        y = np.exp(0.73j * k) * 0.024 * q + 0.0002 * (
            rng.normal(size=q.shape) + 1j * rng.normal(size=q.shape)
        )
        prob = np.linalg.norm(y) ** 2 / 6
        bell = abs(np.trace(q.conj().T @ y) / 6) ** 2
        assert np.linalg.svd(y, compute_uv=False)[-1] ** 2 >= veto.certificate(
            bell, prob - bell, 0
        )


if __name__ == "__main__":
    replay_both()
    print("Both terminal receivers verified")
