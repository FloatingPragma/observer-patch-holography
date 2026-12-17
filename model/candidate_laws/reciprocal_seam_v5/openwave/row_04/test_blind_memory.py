"""Native enclosures for the one-holder scanner and independent history checks."""

import json
from hashlib import sha256
from itertools import combinations

import numpy as np
from flint import acb_mat, arb, arb_mat, ctx

from . import blind_memory as b
from .test_field_release import _sweeps


def _positive(matrix):
    # Sylvester criterion, also valid for a complex Hermitian matrix.
    rows = matrix.tolist()
    for k in range(1, len(rows) + 1):
        block = type(matrix)([r[:k] for r in rows[:k]])
        assert block.det().real > 0


def _certify(case):
    # Integer fields and exponentials of native swaps, independent of the filter.
    u, _ = _sweeps(case)
    d = u.nrows()
    n, pairs = b.schedule(d)
    assert sorted({s - t for t, s in pairs}) == ([4] if d == 3 else [1, 3, 5])
    eye = acb_mat(np.eye(d, dtype=int).tolist())
    powers = [eye]
    for _ in range(n + b.HELD - 1):
        powers.append(u * powers[-1])

    def projector(x):
        p = acb_mat(d, d)
        p[x, x] = 1
        return p

    def pull(e, t):
        return powers[t].conjugate().transpose() * e * powers[t]

    def row(e):
        entries = [e[i, i].real for i in range(d)]
        values = [e[i, j] for i, j in combinations(range(d), 2)]
        return [
            sum(entries) / d,
            *(z - entries[-1] for z in entries[:-1]),
            *(2 * z.real for z in values),
            *(2 * z.imag for z in values),
        ]

    for x in range(d):
        yes = projector(x)
        no = eye - yes
        free = [pull(yes, t) for t in range(n)]
        effects = free + [pull(no * free[s - t] * no, t) for t, s in pairs]
        frame = [row(e) for e in effects]
        design = arb_mat([r[1:] for r in frame])
        assert design.ncols() == d**2 - 1
        assert (design.transpose() * design).det() > 0
        target = arb_mat(
            [
                row(pull(projector(y), t))
                for t in range(n, n + b.HELD)
                for y in range(d)
                if y != x
            ]
        )
        offsets, weights = b.calibration(case, x)
        decoder = arb_mat(np.column_stack((offsets, weights)).tolist())
        actual = decoder * arb_mat([[1] + [0] * (d * d - 1), *frame])
        assert all(abs(z) < arb("1e-11") for z in (actual - target).entries())
        for w in weights:
            assert sum(arb(x) ** 2 for x in w) < arb("2.83") ** 2

        # First record time chosen before any results. Never divide by its probability.
        loss = 1 - abs(u[x, x]) ** 2
        stay = u[x, x] ** 2
        other = powers[2][x, x] - stay
        gain = -2 * (stay.conjugate() * other).real
        assert loss > arb(".499") and gain > arb(".20")
        for h, scale, floor in [(n - 1, loss, ".020"), (n - 2, gain, ".006")]:
            mat = sum(free[:h], acb_mat(d, d))
            _positive(mat * (scale / h) - eye * arb(floor))


def test_every_input_every_reader():
    with ctx.workprec(192):
        for case in b.field_sites.cases():
            _certify(case)


def test_untagged_static_alternatives():
    # This stationary pair is indistinguishable in the single-time arm forever.
    c = b.field_sites.cases()[0]
    u = np.linalg.multi_dot(list(reversed(b.field_release.gates(c))))
    _, basis = np.linalg.eig(u)
    local = abs(basis) ** 2
    w = np.cross(local[0], np.ones(3))
    w *= 0.3 / np.max(abs(w))
    assert np.min(w + 1 / 3) > 0 and abs(sum(w)) < 1e-14
    assert abs(local[0] @ w) < 1e-14 and np.max(abs(local @ w)) > 0.01
    missed = (np.linalg.matrix_power(u, 4) @ np.diag([0, 1, 1]) @ basis)[0]
    assert abs(abs(missed) ** 2 @ w) > 0.118


def test_blind_records():
    data = json.loads(b.OUT.read_bytes())
    assert data["manifest"] == b.field_sites.stream.PIN
    assert data["registration"] == sha256(b.field_sites.FILE.read_bytes()).hexdigest()
    assert (data["trials"], data["seed"], data["comparisons"]) == (b.N, b.SEED, 1528)
    assert len(data["readers"]) == 38
    stats = b.summary(data)
    assert stats.shape == (76, 5)
    assert sum(stats[:, 0]) == 1376
    assert np.max(stats[:, 1]) < 0.0013 and np.max(stats[:, 2]) < 0.0049
    assert np.min(stats[:, 3]) - b.EPS > 0.075
    assert np.min(stats[:, 4]) - np.sqrt(2) * b.EPS > 0.037
    records = iter(data["readers"])
    for case in b.field_sites.cases():
        for x in range(len(case["keys"])):
            reader = next(records)
            for bank, mix in zip(
                reader["banks"], (reader["unmasked_ages"], []), strict=True
            ):
                p, error = b.predict(case, x, bank["training"])
                assert np.all(abs(p - np.asarray(bank["held"]) / b.N) < error)
                train, held, extra = b.probabilities(case, x, mix)
                assert np.max(abs(train - np.asarray(bank["training"]) / b.N)) < 0.0015
                assert np.max(abs(held - np.asarray(bank["held"]) / b.N)) < 0.0015
                assert np.max(abs(extra - np.asarray(bank["motion"]) / b.N)) < 0.0015
                if not mix:
                    assert np.max(abs(held - 1 / len(case["keys"]))) < 1e-12
