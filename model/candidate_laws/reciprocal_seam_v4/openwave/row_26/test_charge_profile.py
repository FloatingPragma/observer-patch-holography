"""Independent interval and full-generator checks for the first steady profiles."""

import json
import numpy as np
from flint import acb, arb, arb_mat, ctx
from scipy.linalg import expm

from . import charge_profile as cp, probe_rank
from .test_path_precision import cycle, position_effects
from ..row_23 import neutral_stress


def test_early_span():
    sector, _, start, loc = cp.guide.open_guide(
        cp.guide.registration()["1235"], [3], [1]
    )
    cb = cp.cb
    d = cb.matched().transpose()
    assert d.nrows() == d.rank() == 4
    saved = json.loads(cp.OUT.read_text())
    seats = [np.flatnonzero(m).tolist() for m in (loc == 1).T]
    with ctx.workprec(192):
        x = [[acb(int(e)) for e in row] for row in start.real]
        gates = list(probe_rank.updates(sector))
        effects = []
        for i in range(7):
            x = cycle(x, [gates[i % 3]])
            effects.append(position_effects(x, seats))
        q = [cb.P[2], cb.P[1], cb.Q]
        price = arb_mat(cb.exact_rows(q).tolist()) / 128
        # Up to 5, the two possibly independent redistributions occur at
        # 3X and 23. The total Q is not in the span even of both combined.
        rows = [effects[3][6], effects[4][1], effects[6][4]]
        early = probe_rank.project(rows, d).tolist() + [price.tolist()[-1]]
        assert not arb_mat(early).det().contains(0)
        six = [effects[5][k] for k in cp.READ]
        m = probe_rank.project([*six, effects[6][4]], d)
        assert not m.det().contains(0)
        inv = m.inv()
        gain = price * inv
        held = probe_rank.project([effects[5][1], effects[5][3]], d) * inv
        for coeff, key in [(gain, "weights_c_b_Q"), (held, "held_2_4")]:
            for i, line in enumerate(saved[key]):
                assert coeff[i, 3].contains(0)
                for j, v in enumerate(line):
                    assert abs(coeff[i, j] - arb(v)) < arb("1e-11")
        # Complement is invisible to all stop-six position measurements
        # (also proved by tracing out spectator 6 before its first hit).
        u = cb.flat([cb.ID[::-1]])
        for op in effects[:6]:
            assert all(t.contains(0) for t in probe_rank.project(op, u).entries())
        assert probe_rank.project([effects[6][4]], u)[0, 0] < arb("-.0122")


def test_withheld_stops():
    loaded = json.loads(cp.OUT.read_text())
    actual = cp.report()
    assert actual["manifest"] == loaded["manifest"]
    assert actual["ranks"] == loaded["ranks"] == [0, 0, 0, 1, 2, 3, 4]
    for k in [
        "slopes",
        "max_gain",
        "weights_c_b_Q",
        "held_2_4",
        "held_5_at_7",
        "complement_slope",
    ]:
        np.testing.assert_allclose(actual[k], loaded[k], rtol=0, atol=1e-11)
    s, _, a, loc = cp.guide.open_guide(cp.guide.registration()["1235"], [3], [1])
    for step in range(7):
        a = expm(-1j * s._generator(s.layers[step % 3])) @ a
        if step < 5:
            continue
        for key, change in zip(loaded["directions"], cp.directions(), strict=True):
            delta = change / (20 if key == "U" else 2048)
            dp = np.diag(a @ delta @ a.conj().T).real @ (loc == 1)
            ref = loaded["arms"][key]
            np.testing.assert_allclose(
                dp, ref["six" if step == 5 else "seven"], rtol=0, atol=1e-13
            )
            if step == 5:
                c, b, q = np.array(loaded["weights_c_b_Q"]) @ dp[cp.READ]
                assert abs(q - 2 * c - 4 * b) < 1e-13
                for obs, want in zip(
                    neutral_stress.frame(1)[0], [0, b, c + b, c + b, b, 0], strict=True
                ):
                    assert abs(np.vdot(obs, delta) - want) < 1e-13
            else:
                err = dp[4] - np.dot(
                    loaded["held_5_at_7"], np.array(ref["six"])[cp.READ]
                )
                expected = loaded["complement_slope"] / 20 if key == "U" else 0
                assert abs(err - expected) < 1e-13
