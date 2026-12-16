"""Replay the charge trials and certify the two independent responses."""

from functools import cache
import json

from flint import acb, arb, ctx
import numpy as np

from . import fork_current as f


def test_complete_matched_subspace_and_controls():
    words = f.WORDS
    assert len({w[:3] for w in words}) == len({w[3:] for w in words}) == 4
    ix = [f.stress.nb.WORDS.index(w) for w in words]
    q, j, h = f.stress.frame(1)
    p = f.stress.nb.P[2]
    for x in (q, j, h):
        assert not x[:, ix[0], ix[2]].any()
    assert np.array_equal(
        j[2][np.ix_(ix, ix)], np.kron(np.eye(2), [[-0.5, -1j], [1j, 0.5]])
    )

    fixed, filled = f.effects(0), f.effects(4)
    for key, pair in fixed.items():
        turn = [2, 3, 0, 1]
        np.testing.assert_allclose(
            pair[:, turn][:, :, turn], filled[key], atol=1e-13, rtol=0
        )
        if key in ("1@3", "Y@4"):
            np.testing.assert_allclose(
                pair, np.stack([np.eye(4)] * 2) * pair[0, 0, 0], atol=1e-13, rtol=0
            )
        if key in (*f.SITES, "X@4"):
            e = (pair + filled[key]) / 2
            a, b = f.row(e)
            diff = e[1] - e[0] - (a * j[2] + b * p)[np.ix_(ix, ix)]
            np.testing.assert_allclose(
                diff, np.diag(diff.diagonal()), atol=1e-13, rtol=0
            )
    saved = json.loads(f.OUT.read_text())
    reported = f.report()
    assert saved["manifest"] == reported["manifest"] and saved["leaves"] == list(
        f.SITES
    )
    for name in ("inverse", "current_odd_matrix", "held_home"):
        np.testing.assert_allclose(saved[name], reported[name], atol=1e-9, rtol=1e-12)
    rows = saved["responses"]
    for key, r in reported["responses"].items():
        for name, v in r.items():
            np.testing.assert_allclose(rows[key][name], v, atol=1e-13, rtol=0)
    assert rows["1@9"]["hidden_joint"] < -0.00495
    assert rows["Y@10"]["hidden_joint"] < -0.01049
    assert rows["1@6"]["fixed_spare_memory"] < -0.0177
    assert rows["Y@7"]["fixed_spare_memory"] > 0.00389


def test_interval_inverse():
    # Independent two-site exponentials with the actual electric orbit prices.
    # Recover both conditional interference columns from the Y-empty case.
    s, launch, loc = f.experiment(0)
    with ctx.workprec(112):
        i = acb(0, 1)
        g = arb.pi() / 4

        @cache
        def coefficients(a, b):
            mean = g + arb(a + b) / 216
            d = arb(a - b) / 216
            w = (g * g + d * d).sqrt()
            phase = (-i * mean).exp()
            t = i * phase * w.sin() / w
            return phase * w.cos() - d * t, t * g

        x = np.array([[acb(int(y.real)) for y in row] for row in launch], dtype=object)
        flux = np.array(s.fluxes) ** 2
        out = {}
        for k in range(7):
            layer = s.layers[k % 3]
            idle = flux[:, sorted(set(range(7)) - set(layer))].sum(axis=1)
            x = x * np.array([(-i * int(e) / 108).exp() for e in idle])[:, None]
            for edge in layer:
                swap = s.swaps[edge]
                costs = flux[:, edge]
                a, b = np.array(
                    [
                        coefficients(int(c), int(v))
                        for c, v in zip(costs, costs[swap], strict=True)
                    ]
                ).T
                x = a[:, None] * x + b[:, None] * x[swap]
            if k == 0:
                hit = (loc[:, 6] == 1)[:, None].astype(int)
                x = np.column_stack([x * hit, x * (1 - hit)])
            if k in (3, 5, 6):
                seat = {3: 6, 5: 0, 6: 7}[k]
                a, b = np.hsplit(x[loc[:, seat] == 1], 2)
                effect = -a.conj().T @ b - b.conj().T @ a
                z = (effect[0, 1] + effect[2, 3]) / 2
                out[k] = (-z.imag, -2 * z.real)
        a, b = out[5]
        c, d = out[6]
        det = a * d - b * c
        assert det < arb("-0.000066")
        assert a > arb(".01017") and c > arb(".00562")
        assert (abs(c) + abs(a)) / abs(det) < 240
        assert (abs(d) + abs(b)) / abs(det) < 641
        u, v = out[3]
        assert (abs(u * d - v * c) + abs(v * a - u * b)) / abs(det) < arb("4.84")
