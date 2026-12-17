"""Independent tests of the minimum input needed by the source comparison."""

import json
from fractions import Fraction as F
from math import exp

import numpy as np

from . import bit
from . import comparison as c


def test_public_replay_and_banks():
    data = json.loads((bit.ROOT / "bit.json").read_text())
    bit.experiment.replay(bit.run(), data)
    previous = json.loads((bit.ROOT / "bounds.json").read_text())
    assert previous["manifest"] == data["manifest"]
    for mode in ("ray", "mixture", "shuffle"):
        for entry, f in zip(data[mode], bit.panel.settings(), strict=True):
            rates, widths = bit.infer(entry).T
            n = np.array(f.normal, float)
            vector = (
                np.array([0.0, 0.0, 0.0])
                if mode == "mixture"
                else np.array([0.6, 0.8, 0.0])
            )
            E2 = (n[0] + n[1:] @ vector) ** 2
            B = E2 + vector @ vector - 1
            raw = E2 - float(f.gain) ** 2 * (B / 54) ** 2
            if mode == "shuffle":
                assert abs(rates[0]) < widths[0] and abs(rates[2] - E2) > widths[2]
            else:
                target = np.array([raw, B, E2, (3 * E2 - B) / 2])
                assert np.all(np.abs(rates - target) < widths)
        if mode != "shuffle":
            pair = bit.infer(data[mode][0])
            seven, err = previous[mode]["trace_reversed_00_in_source_units"]
            assert abs(seven - pair[-1, 0]) < err + pair[-1, 1]
            for x, (read, width) in zip(
                [0, *c.X], previous[mode]["central_and_shell_predictions"], strict=True
            ):
                a = c.STRENGTH / 4 * np.array([1 + float(x), -(1 - float(x)) / 3])
                expected = a @ pair[[2, 1], 0]
                error = abs(a) @ pair[[2, 1], 1]
                assert abs(expected - read) < width + error and expected > error
    assert 6 * 33 * exp(-bit.TAIL) < 7e-12


def test_blind_old_alphabet_and_one_bit():
    m, mu = bit.signs(bit.panel.settings()[0], True)
    assert (m, mu) == (1, 0)
    high = bit.table(m, mu, 1, False)
    low = bit.table(m, mu, -1, False)
    assert (high.sum(axis=0) == low.sum(axis=0)).all()
    assert (high.sum(axis=1) == low.sum(axis=1)).all()
    assert (high[:, 2] == [F(3, 8), F(1, 8)]).all()
    assert sum(abs(high - low).ravel()) / 2 == F(1, 2)
    assert (bit.table(m, mu, 1, True) == bit.table(m, mu, -1, True)).all()
    # Disclosing Z in advance keeps its prior fixed across interventions.
    for energy, mean in [(F(1), F(1, 54)), (F(7, 9), F(1, 13))]:
        u, l = [bit.table(energy, mean, t, False) for t in (1, -1)]
        assert (u.sum(axis=1) == l.sum(axis=1)).all()
        assert 2 * ((u - l)[1, :2].sum() - (u - l)[0, :2].sum()) == energy - mean**2


def test_activation_bound_and_ambiguity():
    data = json.loads((bit.ROOT / "bit.json").read_text())
    # With the unsigned intensity and filter gain withheld.
    for name, minimum in (("ray", 0.2498008), ("mixture", 0.2498354)):
        rest = data[name][0]
        lo, hi = bit.activation_bound({k: rest[k] for k in ("marks", "n")})
        assert minimum < lo < minimum + 1e-7 and hi == 0.25
    for z in (1, -1):
        # Same observed table for a weaker slope or a lower pass rate.
        assert np.array_equal(
            bit.table(F(1), F(0), z, False, F(1, 8)),
            bit.table(F(1, 2), F(0), z, False, F(1, 4)),
        )
    for activation in (F(0), F(1, 8), F(1, 4)):
        m, mu = F(7, 9), F(1, 13)
        p, q = [bit.table(m, mu, z, False, activation) for z in (1, -1)]
        difference = p - q
        measured = 2 * (difference[1, :2].sum() - difference[0, :2].sum())
        assert measured == 4 * activation * (m - mu**2)


def test_free_response_and_entropy():
    from itertools import product
    from math import log2

    for m, mu in ((F(1), F(0)), (F(1), F(1, 54)), (F(7, 9), F(1, 13))):
        p, q = [bit.table(m, mu, z, False) for z in (1, -1)]
        for response in (F(-1), F(-1, 3), F(0), F(1, 2), F(1)):
            shift = response * (m - mu**2) / 4
            assert bit.grant(p, response) == F(1, 2) + shift
            assert bit.grant(q, response) == F(1, 2) - shift
        # All deterministic binary postprocessings of the six answers.
        maxima = []
        for pattern in product([0, 1], repeat=6):
            effect = np.array(pattern).reshape(2, 3)
            gap = ((p - q) * effect).sum()
            assert gap <= (m - mu**2) / 2
            if gap == (m - mu**2) / 2:
                maxima.append(pattern)
        assert maxima == [(0, 0, 1, 1, 1, 0)]
    p = bit.table(F(1), F(0), 1, False)
    blank = p[:, 2].sum()
    bits = -sum(z * log2(z / blank) for z in p[:, 2])
    assert abs(bits - 0.40563906223) < 1e-10
    sharp = bit.table(F(1), F(1, 54), 1, False, F(0))
    assert sharp[1, 2] / sharp[:, 2].sum() == F(55, 108)
