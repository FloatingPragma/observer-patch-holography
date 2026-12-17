"""Independent interval arithmetic on the permutation words of the vacancy."""

import json
from collections import defaultdict

import numpy as np
from flint import acb, arb, ctx

from ...openwave.row_26 import matched_sources
from . import beam_parity as p
from .test_motion import same, saved


def interval_response():
    # Positions I,G,H,V along a line. A vacancy at l costs (3-l)/108.
    # A permutation on the three remaining letters represents the
    # colour map. Only two distinct three-cycles have nonzero slope.
    g = arb.pi() / 4
    half = arb(1) / 216
    omega = (g * g + half * half).sqrt()
    i = acb(0, 1)
    h = (-i * (g + half)).exp()
    a = h * (omega.cos() + i * (half / omega) * omega.sin())
    b = h * (omega.cos() - i * (half / omega) * omega.sin())
    t = h * i * (g / omega) * omega.sin()
    z = (-i * (2 * half)).exp()
    paths = {(3, "012"): acb(1)}
    result = []
    for contact in [0, 1, 2, 0, 1, 2, 0, 1]:
        after = defaultdict(acb)
        for (v, letters), amp in paths.items():
            if v in (contact, contact + 1):
                q = amp * z ** (2 - contact)
                after[v, letters] += q * (b if v == contact else a)
                after[2 * contact + 1 - v, letters] += q * t
            else:
                j = contact - int(v < contact)
                flip = letters[:j] + letters[j : j + 2][::-1] + letters[j + 2 :]
                q = amp * z ** (3 - v) / (1 + i)
                after[v, letters] += q
                after[v, flip] += q * i
        paths = after

        def slope(v, paths=paths):
            words = {s: a for (k, s), a in paths.items() if v == k}
            ans = acb(0)
            for s, a in words.items():
                for h, b in words.items():
                    if all(x != y for x, y in zip(s, h, strict=True)):
                        ans -= 2 * a.conjugate() * b
            assert ans.imag.contains(0)
            return ans.real

        result.append([slope(k) for k in [3, 2, 1, 0]])
    return result


def test_earliest_separation():
    with ctx.workprec(152):
        rates = interval_response()
        for j, row in enumerate(rates):
            assert all(x.rad() < 1e-35 for x in row)
            if j < 7:
                assert all(x.contains(0) for x in row)
        v, h, g, i = rates[-1]
        assert v.contains(0) and i.contains(0) and (g + h).contains(0)
        assert arb(".1249517") < h < arb(".1249519")
        assert arb(".02082528") < h / 6 < arb(".02082533")


def test_reconstruct_switch_with_blind_pair_controls():
    assert json.loads(json.dumps(matched_sources.report(), default=str)) == json.loads(
        p.MATCHED.read_bytes()
    )
    score = p.make()
    same(score, saved("beam_parity_score"))
    for t, raw in saved("beam_parity")["receivers"].items():
        obs = score["receivers"][t]
        assert abs(obs["switch_coefficient"] - 0.1249518) < 12 * p.EPS
        assert max(v["error"] for v in obs["transfers"].values()) < 2.1e-7
        assert abs(obs["determinant"]) > 1.88e-5
        counts, _ = p.measure(raw)
        # First write at A resolves only the G and I changes. At C the
        # same value marks every occupied V. Their roles switch.
        for name in ["exchange+", "exchange-", "selected", "remaining"]:
            earlier = counts[name][5]
            assert earlier[3] == 0
        first = np.array([x[0] for x in raw["pilot"]]) / 1e6
        compare = (counts["exchange+"] - counts["exchange-"])[5] @ first
        other = (counts["selected"] - counts["remaining"])[7] @ first
        if t == "A":
            assert abs(compare) < 1e-8 and abs(other) > 0.00014
        else:
            assert abs(compare) > 0.00005 and abs(other) < 1e-7
