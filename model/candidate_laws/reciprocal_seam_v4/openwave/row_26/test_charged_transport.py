"""Independent rotation intervals and all-input continuity test."""

import json

import numpy as np

from . import charged_transport as t
from .history_check import compare
from ..transfer.price_test import eliminate, iv, phase


def test_transport_and_untagged_limit():
    record = json.loads(t.OUT.read_bytes())
    compare(t.read(), record)
    assert record["minus"]["score"] - record["plus"]["score"] > 0.758
    _, a, b = t.guide()
    words, x, y = t.guide(True)
    lift = (words == 0) / 2
    assert np.max(abs(x @ lift - lift @ a)) < 1e-13
    assert np.max(abs(y @ lift - lift @ b)) < 1e-13
    for phase_no, (u, v) in enumerate(((a, b), (b, a))):
        q = t.local(u, v)
        for i in range(5):
            outside = [j for j in range(5) if abs(i - j) > 1]
            assert not q[i][outside].any()
        total = q.sum(axis=0)
        assert np.linalg.eigvalsh(total)[0] > 0.24
        for i in range(4):
            diff = u.conj().T @ t.local(v, u)[: i + 1].sum(axis=0) @ u - q[: i + 1].sum(
                axis=0
            )
            if i % 2 == phase_no:
                mask = np.ones((5, 5), bool)
                mask[i : i + 2, i : i + 2] = False
            else:
                mask = np.ones((5, 5), bool)
                mask[max(i - 1, 0) : i + 3, max(i - 1, 0) : i + 3] = False
            assert np.max(abs(diff[mask])) < 1e-13
        assert np.max(abs(u.conj().T @ t.local(v, u).sum(axis=0) @ u - total)) < 1e-13
    # In the equal-charge case recover exactly the earlier five-visit score.
    _, a, b = t.guide(marker=2)
    expected = np.zeros((5, 5), complex)
    ident = np.eye(5)
    u = ident
    for n, weights in enumerate(t.base.WINDOW):
        for j, w in zip(([0, 2] if n % 2 == 0 else [3, 1]), weights, strict=True):
            d = ident[j] - ident[j + 1]
            expected += w * u.conj().T @ (np.outer(d, d) / 2) @ u
        u = (a, b)[n % 2] @ u
    assert np.max(abs(expected - t.local(a, b).sum(axis=0))) < 1e-13


def visit(words, k):
    # Use Gauss balance starting with vacancy at 483. Each three-colour
    # swap involving different colours leaves its field unchanged.
    delta = (2, 3, 4, -1)[k]

    def angle(w):
        f = delta - int(w.index(0) <= k) + int(k >= 3)
        return iv.mpf(f * f) / 108

    g = iv.pi / 4
    rows = []
    for i, w in enumerate(words):
        f = angle(w)
        other = w.copy()
        other[k], other[k + 1] = w[k + 1], w[k]
        if w == other:
            rows.append({i: phase(f)})
            continue
        d = (angle(other) - f) / 2
        h = iv.sqrt(g * g + d * d)
        factor = phase(g + f + d)
        sine = iv.sin(h) / h
        rows.append(
            {
                i: factor * iv.mpc(iv.cos(h), d * sine),
                words.index(other): factor * iv.mpc(0, g * sine),
            }
        )
    return rows


def operator(words):
    n = len(words)
    result = [[iv.mpc(int(i == j)) for j in range(n)] for i in range(n)]
    for active in ((0, 2), (1, 3)):
        for k in range(4):
            turns = visit(words, k)
            if k not in active:
                turns = [
                    {
                        i: phase(
                            iv.mpf(
                                ((2, 3, 4, -1)[k] - int(w.index(0) <= k) + int(k >= 3))
                                ** 2
                            )
                            / 108
                        )
                    }
                    for i, w in enumerate(words)
                ]
            result = [
                [sum(v * result[i][j] for i, v in row.items()) for j in range(n)]
                for row in turns
            ]
        result = [[phase(-iv.mpf(15) / 108) * v for v in row] for row in result]
    return result


def test_interval_interpolation():
    words, x, y = t.guide(True)
    rows = words.tolist()
    step = operator(rows)
    assert all(
        abs(step[i][j] - complex((y @ x)[i, j])) < 1e-13
        for i in range(20)
        for j in range(20)
    )
    mask = [np.flatnonzero(abs(row) > 1e-15) for row in y @ x]
    assert all(
        abs(step[i][j]) == 0 for i in range(20) for j in range(20) if j not in mask[i]
    )
    vectors = [
        [[0, -2, 0, 1 - 1j, 2 * sign][w.index(0)] for w in rows] for sign in (-1, 1)
    ]
    entries = []
    diff = []
    power = step
    for n in range(1, max(t.POWERS) + 1):
        if n in t.POWERS:
            entries.append([power[i][j] for i, j in t.PAIRS])

            def value(z):
                return (
                    sum(
                        power[i][j] * (z[i].conjugate() * z[j])
                        for i in range(20)
                        for j in range(20)
                    )
                    / 40
                )

            diff.append(value(vectors[0]) - value(vectors[1]))
        if n < max(t.POWERS):
            power = [
                [sum(step[i][h] * power[h][j] for h in mask[i]) for j in range(20)]
                for i in range(20)
            ]
    # Same signed input encoded in the symmetric colour space.
    gap = -2 * (diff[0] * (1 - 1j)).real
    assert gap > iv.mpf(".758") and gap < iv.mpf(".759")
    assert abs(eliminate(entries)) > iv.mpf("2e-10")
    _, bound = eliminate(entries, diff)
    assert bound < iv.mpf("29.22")


def test_local_readouts():
    data = json.loads(t.OUT.read_bytes())
    for k in ("minus", "plus"):
        _, a, b = t.guide()
        for predicted, raw in zip(data[k]["local"], data[k]["readings"], strict=True):
            rho = np.diag(np.array(raw["position"], complex))
            for (j, d), (x, y, pos, neg) in zip(
                ((j, d) for d in (1, 2) for j in range(5 - d)), raw["rays"], strict=True
            ):
                rho[j, j + d] = (x - y - 1j * (pos - neg)) / 2
                rho[j + d, j] = rho[j, j + d].conjugate()
            assert np.allclose(
                [np.vdot(h, rho).real for h in t.local(a, b)],
                predicted,
                rtol=0,
                atol=1e-13,
            )
            a, b = b, a
    assert (
        data["minus"]["readings"][0]["position"]
        == data["plus"]["readings"][0]["position"]
    )
