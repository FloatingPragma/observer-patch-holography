"""Independent spectral enclosures and fresh propagation from the registered generators."""

import json
from hashlib import sha256
from itertools import permutations

import numpy as np
from flint import acb, acb_mat, arb, arb_mat, ctx

from . import local_memory as m
from .test_field_release import _sweeps


def certify(case):
    # _sweeps rebuilds the native matrix exponential from integer exchanges
    # and squared flux readings, separately from the closed-form decoder.
    u, _ = _sweeps(case)
    z, left, right = u.eig(left=True, right=True)
    h = case["keys"].index(case["tag"])
    d = len(z)
    order = sorted(range(d), key=lambda j: -float((left[j, h] * right[h, j]).real))
    freq = [z[i] for i in order]
    assert all(abs(a - b) > 0 for a, b in permutations(freq, 2))

    def proj(i, y, x):
        return right[y, order[i]] * left[order[i], x]

    w = [proj(i, h, h).real for i in range(d)]
    assert all(w[j] > w[j + 1] for j in range(d - 1))
    b = 0 if d == 3 else 2
    assert 4 * w[b] * (1 - w[b]) > arb(".814") ** 2
    assert arb(".2096") < w[b] < arb(".556")
    n = 8 if d == 3 else 25
    pairs = list(permutations(range(d), 2))
    nodes = [acb(1), *(freq[i] * freq[j].conjugate() for i, j in pairs)]
    mat = acb_mat([[t**r for t in nodes] for r in range(n)])
    dual = mat.conjugate().transpose()
    gram = dual * mat
    assert abs(gram.det()) > 0
    extract = ((gram.inv()) * dual).tolist()
    for x in range(d):
        lens = m.calibration(case, x)
        a = lens["weights"]
        n = lens["length"]
        assert lens["b"] == b and n == (8 if d == 3 else 25)
        assert abs(arb(lens["strength"]) - w[b].sqrt()) < arb("1e-11")
        angles = [proj(i, x, x).real.sqrt() for i in range(d)]
        assert all(v > 0 for v in angles)
        # Enclose the exact left inverse, independently of the implemented
        # SVD. A positive-definite difference bounds the norm for real records.
        exact = [
            [v / (angles[i] * angles[b]) for v in extract[1 + pairs.index((i, b))]]
            for i in lens["other"]
        ]
        flat = arb_mat(
            [[v.real for v in row] for row in exact]
            + [[v.imag for v in row] for row in exact]
        )
        k = flat.nrows()
        slack = (
            arb_mat(np.eye(k, dtype=int).tolist()) * arb("2.503") ** 2
            - flat * flat.transpose()
        )
        for j in range(1, k + 1):
            assert arb_mat([row[:j] for row in slack.tolist()[:j]]).det() > 0
        filt = acb_mat(a.tolist())
        assert sum(abs(y) ** 2 for row in filt.tolist() for y in row) < arb("4.02") ** 2
        # Response to every spectral matrix element, diagonals included.
        # Projectors in the exact eigenbasis with detector entries real positive.
        modes = [freq[i] * freq[j].conjugate() for i in range(d) for j in range(d)]
        frames = acb_mat(
            [
                [angles[k // d] * angles[k % d] * t**r for k, t in enumerate(modes)]
                for r in range(n)
            ]
        )
        recovered = filt * frames
        for row, ref in enumerate(lens["other"]):
            for k in range(d * d):
                assert abs(recovered[row, k] - int(k == ref * d + b)) < arb("1e-11")
        # The calibrated forecast advances only the observed window and eight stops.
        for stage, gates in enumerate(lens["destination"], n):
            for y in range(d):
                for i in range(d):
                    target = freq[i] ** stage * proj(i, y, x) / angles[i]
                    assert abs(target - acb(complex(gates[y, i]))) < arb("1e-11")


def test_every_receiver_every_start():
    with ctx.workprec(192):
        for c in m.field_release.cases():
            certify(c)


def test_noise_bounds_and_held_predictions():
    record = json.loads(m.OUT.read_bytes())
    assert record["manifest"] == m.field_sites.stream.PIN
    assert record["registration"] == sha256(m.field_sites.FILE.read_bytes()).hexdigest()
    assert (record["seed"], record["copies_per_setting"]) == (m.SEED, m.N)
    assert record["comparisons"] == m.COMPARISONS == 1336
    count = 0
    for case, path in zip(m.field_release.cases(), record["paths"], strict=True):
        assert case["keys"] == path["keys"] and case["tag"] == path["tag"]
        turn = m.field_release.gates(case)
        h = path["keys"].index(case["tag"])
        size = len(path["keys"])
        steps = np.linalg.multi_dot(list(reversed(turn)))
        # First contact with h. Copying yes/no suffices because only two locations occur.
        hit = m.field_release.launch(case)
        for u in turn:
            hit = u @ hit
            if abs(hit[h]) < 0.999:
                assert np.count_nonzero(abs(hit) > 1e-10) == 2
                assert max(abs(hit) ** 2) < 0.501
                break
        else:
            raise AssertionError("No first exchange")
        assert [b["reader"] for b in path["banks"]] == case["keys"]
        for x, bank in enumerate(path["banks"]):
            design = m.calibration(case, x)
            age = bank["unmasked_start"]
            assert 1 <= age <= 4096
            e = m.field_release.launch(case)
            direct = np.linalg.matrix_power(steps, age) @ e
            control = np.outer(e, e)
            marked = False
            for g in turn:
                control = g @ control @ g.conj().T
                if not marked and control[h, h].real < 0.999:
                    control = np.diag(np.diag(control))
                    marked = True
            waiting = np.linalg.matrix_power(steps, age - 1)
            control = waiting @ control @ waiting.conj().T
            for a, b in zip(bank["early"], bank["copied"], strict=True):
                assert abs(a / m.N - abs(direct[x]) ** 2) < 0.001
                assert abs(b / m.N - control[x, x].real) < 0.001
                direct = steps @ direct
                control = steps @ control @ steps.conj().T
            live = m.decode(design, bank["early"])
            ctrl = m.decode(design, bank["copied"])
            for key, expected in [
                ("free_score", live["memory"]),
                ("copy_score", ctrl["memory"]),
                ("score_error", live["memory_error"]),
                ("held_error", live["forecast_error"] + m.EPS),
            ]:
                assert abs(bank[key] - expected) < 1e-8
            assert live["memory"] - live["memory_error"] > 0.807
            assert ctrl["memory"] + ctrl["memory_error"] < 0.505
            assert bank["held_error"] < 0.008
            np.testing.assert_allclose(
                live["prediction"],
                np.asarray(bank["predicted_billionths"]) / 1e9,
                atol=1e-8,
                rtol=0,
            )
            for prediction, arrivals in zip(
                live["prediction"], bank["held"], strict=True
            ):
                rates = np.asarray(arrivals) / m.N
                assert np.max(abs(rates - abs(direct) ** 2)) < 0.001
                assert np.max(abs(prediction - rates)) < bank["held_error"]
                count += size - 1
                direct = steps @ direct
    stats = m.summary(record)
    assert count == 688 and stats.shape == (38, 8)
    assert stats[:, 4].max() < 0.0007
    assert stats[:, 5].sum() == 296 and stats[:, 6].sum() == 207


def test_detector_does_not_grant_unmeasured_launch_or_phase():
    # A local constant and the trace are just two constraints on the
    # stationary weights. Another site can still distinguish them.
    case = m.field_release.cases()[0]
    u = np.linalg.multi_dot(list(reversed(m.field_release.gates(case))))
    _, v = np.linalg.eig(u)
    b = abs(v) ** 2
    direction = np.cross(b[0], np.ones(3))
    p = np.ones(3) / 3
    q = p + 0.3 * direction / np.max(abs(direction))
    assert q.min() > 0 and abs(q.sum() - 1) < 1e-14
    assert abs(b[0] @ (p - q)) < 1e-14 and np.max(abs(b @ (p - q))) > 0.01
    cal = m.calibration(case, 0)
    assert np.max(abs(cal["weights"] @ np.ones(8))) < 1e-12
