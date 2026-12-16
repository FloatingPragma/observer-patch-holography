"""Independent interval propagators, unseen input phases and end-to-end precision."""

from itertools import permutations
import json

from flint import acb, acb_mat, arb, arb_mat, ctx
import numpy as np

from . import motion_reader as m


def history(marked):
    # Word order is the physical path. No registered-sector matrix is imported here.
    seed = (2 if marked else 1, 1, 5, 1, 1)
    words = sorted(set(permutations(seed)))
    starts = [seed, (1, 1, 5, 2, 1)] if marked else [seed]
    assert len(words) == (20 if marked else 5)
    x = acb_mat([[int(u == v) for v in starts] for u in words])

    def turn(first):
        h = []
        for w in words:
            p = arb(16 * abs(w.index(5) - 2)) / 108
            swapped = [
                w[:i] + (w[i + 1], w[i]) + w[i + 2 :] for i in (first, first + 2)
            ]
            h.append(
                [
                    p * int(w == v)
                    + arb.pi() / 4 * (2 * int(w == v) - swapped.count(v))
                    for v in words
                ]
            )
        return (acb(0, -1) * acb_mat(h)).exp()

    turns = [turn(0), turn(1)]
    for t in range(7):
        x = turns[t % 2] * x
        rows = []
        for j in range(5):
            k = [i for i, w in enumerate(words) if w.index(5) == j]
            p = [sum(abs(x[i, col]) ** 2 for i in k) for col in range(len(starts))]
            if marked:
                cross = 2 * sum(x[i, 0].conjugate() * x[i, 1] for i in k)
                p.extend([cross.real, cross.imag])
            rows.append(p)
        yield rows


def test_interval_rank_and_phase():
    with ctx.workprec(128):
        for t, (blank, answers) in enumerate(
            zip(history(False), history(True), strict=True), 1
        ):
            rows = [
                [p - b, q - b, x, y]
                for (b,), (p, q, x, y) in zip(blank, answers, strict=True)
            ]
            b, g = m.calibration(t)
            for expected, actual in ((b[:, None], blank), (g, rows)):
                assert all(
                    abs(v - arb(float(u))) < arb("1e-12")
                    for vrow, urow in zip(actual, expected, strict=True)
                    for v, u in zip(vrow, urow, strict=True)
                )
            if t == 3:
                assert rows[2][0] > arb(".079")
            if t == 4:
                assert abs(arb_mat([x[:3] for x in rows[1:4]]).det()) > arb(".000001")
            if t == 5:
                det = arb_mat(rows[:4]).det()
                assert arb("-1.37154e-5") < det < arb("-1.37153e-5")
                assert (
                    max(
                        sum(abs(d) for d in row)
                        for row in arb_mat(rows[:4]).inv().tolist()
                    )
                    < 46
                )


def test_unknown_input_dephasing_and_held_locations():
    # One unobserved label per column. The last input has the same populations as
    # the first but contains a perfect record of the transmitted branch.
    x = np.array([[0.3, 0], [0.3, 0], [0.3, 0]])
    y = np.array([[0.4 + 0.5j, 0], [0.4 - 0.5j, 0], [0, 0.4 + 0.5j]])
    rates = m.observe(5, x, y, 1.0)
    out = m.decode(rates)
    np.testing.assert_allclose(
        out,
        [[0.09, 0.41, 0.12, -0.15], [0.09, 0.41, 0.12, 0.15], [0.09, 0.41, 0, 0]],
        atol=2e-12,
        rtol=0,
    )
    assert max(abs(rates[0] - rates[1])) > 0.03
    for t in (6, 7):
        b, g = m.calibration(t)
        np.testing.assert_allclose(
            b + out @ g.T, m.observe(t, x, y, 1.0), atol=2e-12, rtol=0
        )
    early = np.vstack([m.calibration(t)[1] for t in range(1, 5)])
    assert np.linalg.matrix_rank(early, tol=1e-10) == 3
    z = np.linalg.svd(early)[2][-1]
    assert np.max(abs(m.calibration(5)[1] @ z)) > 0.01


def test_replay_and_sign_scan():
    expected = json.loads(m.OUT.read_text())
    actual = m.report()
    assert actual["settings"] == expected["settings"] == 1606
    assert expected["path"] == list(actual["path"])
    for k in ("blank", "response", "det", "inverse_gain"):
        np.testing.assert_allclose(actual[k], expected[k], atol=1e-10, rtol=0)
    for k, v in expected["example"].items():
        np.testing.assert_allclose(actual["example"][k], v, atol=1e-10, rtol=0)
    ex = actual["example"]
    assert ex["rates"][0][-1] - ex["dephased"][-1] > 0.0025
    for exp, row in zip(expected["rows"], actual["rows"], strict=True):
        assert row["name"] == exp["name"]
        for a, b in zip(exp["appointments"], row["appointments"], strict=True):
            assert a["stop"] == b["stop"]
            for key in ("blank", "moments", "max_errors"):
                np.testing.assert_allclose(a[key], b[key], atol=1e-8, rtol=0)
            assert max(b["max_errors"]) < 1e-10
            np.testing.assert_allclose(row["scan"], exp["scan"], atol=1e-8, rtol=0)
            np.testing.assert_allclose(b["moments"], row["scan"], atol=1e-8, rtol=0)


def test_contrast_error_amplification():
    i, j, _, h = m.layout(404)
    undo = np.linalg.inv(m.calibration(5)[1][:4])
    hit = np.zeros_like(h[0])
    hit[j - i == 1, 0] = 1
    hit[-1, 1] = 1
    assert np.sum(abs(hit @ undo)) < 18261
    for stop in m.solo.d.STOPS:
        n = m.solo.d.N
        a = m.solo.d.marks.ORIGIN + stop / n
        matrix = [[-n, 0, 0], [-a * n, 1, 0], [-n * a * a - 1 / n, 2 * a, -1 / n]]
        slopes = np.einsum("jk,kab,bt->jat", matrix, h, undo)
        assert np.all(abs(slopes).sum(axis=(1, 2)) < [5.63e7, 3.1e7, 1.76e7])
