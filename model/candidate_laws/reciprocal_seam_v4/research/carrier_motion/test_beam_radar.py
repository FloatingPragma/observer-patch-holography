"""Cross-check signed echo means through vacancy histories and face recurrences."""

import json
from fractions import Fraction as F
from hashlib import sha256

import numpy as np
import pytest
from flint import arb, ctx

from ...openwave.row_26 import outside_words as ow
from . import beam_radar as b
from . import test_beam_tides as prior

DOC = json.loads(b.RAW.read_bytes())


def drives(stage):
    with ctx.workprec(190):
        hist = list(ow.history(8))[6 + stage]
        for kind, (a, m, c), den in [
            ("binary", (5, -4, -1), 18000),
            ("ternary", (-20, 40, -20), 54000),
        ]:
            for sign, tag in ((1, "+"), (-1, "-")):
                swap = arb(1) / 3 + arb(sign * (a - c)) / den
                cycle = arb(1) / 9 + arb(sign * (2 * a + 2 * c - m)) / (2 * den)
                args = [arb(1), swap, swap, swap, cycle, arb(0)]

                def term(i, j, state=hist, u=args):
                    return complex(
                        sum(
                            x * y
                            for x, y in zip(
                                ow.trace_row(state, 3 - i, 3 - j), u, strict=True
                            )
                        )
                    )

                i = 1 - stage
                yield (
                    kind + tag,
                    (np.array([term(j, j).real for j in range(4)]), term(i, i + 1)),
                )


def test_means():
    C, A, row, col, _ = prior.chart()
    L = C.T @ C
    units = ow.OUT.with_name("two_units.json")
    assert sha256(units.read_bytes()).hexdigest() == DOC["two_units"]
    assert np.array_equal(row("KP") @ C, (row("JK") + row("IK")) @ C)
    assert np.array_equal(row("PW") @ C, (row("KP") - row("PV")) @ C)
    p, k, d, j = [row(t) for t in ["PV", "KP", "PW", "JK"]]
    # Recover K from KP and the divergence at K. The sum with the
    # actual detector must include the constant electric contribution.
    actual = row("IK") + row("JK")
    assert np.allclose(col @ (actual - k), 3)
    setups = {
        "P": (p, actual, p),
        "K": (actual, p, actual),
        "D": (d, actual, p),
        "A": (d, actual, d),
        "B": (d, j, d),
        "C": (d, j, p),
    }
    total = 0
    for n, family in enumerate(prior.preparations()):
        family.update(dict(drives(n)))
        for label in ("step", "mirror", "both", "shear"):
            family[label] = family["blank"]
        moving = ("HG", "VH")[n]
        m = row(moving)
        ix = 1 - n
        a = m @ C
        r = 1 / (9 * A)
        v = a - L @ (r * a)
        var = 9 * (v @ v + 9 * ((r * a) @ (r * a)))
        mu = -col[ix] @ C @ (r * a)
        for name, record in DOC["trials"][moving].items():
            prob, cross = family[name]
            start = prob @ col
            t = {"step": 31 / 32, "both": 33 / 32}.get(name, 1)
            r3 = t * r
            if name == "both":
                r3[:3] *= np.array([17, 15, 18]) / 16
            elif name == "shear":
                r3[1] *= 1 + 2**-20
            for key, (launch, mirror, home) in setups.items():
                gain = 1 if name != "mirror" else 2 + int(key in "BC")
                s = mirror @ C
                for values, (pilot, sign) in zip(record[key], b.SIGNS, strict=True):
                    impulse = 9 * pilot * launch @ C
                    mean = mu + impulse @ (r * a)
                    Q, J = (
                        (0, 0)
                        if name == "held"
                        else prior.response(
                            prob[ix : ix + 2], cross, mean, var, (r * a) @ a, a @ v / 6
                        )
                    )
                    f = impulse - start @ C
                    # Sum the two mirror insertions in the face recurrence.
                    x1 = r * f
                    hit1 = mirror @ start + s @ x1
                    g = f - L @ x1 - start @ C - J * a + sign * gain * hit1 * s
                    x2 = x1 + r * g
                    hit2 = mirror @ start + s @ x2
                    last = g - t * (L @ x2 + start @ C + Q * a) + sign * gain * hit2 * s
                    x3 = x2 + r3 * last
                    expected = home @ start + (home @ C) @ np.stack(
                        (x1, x2, x3), axis=1
                    )
                    assert np.max(abs(expected - values)) < 1e-12, (moving, name, key)
                    total += 3
    assert total == 2304


def test_step_and_signs():
    answer = b.make()
    assert answer == json.loads((b.HERE / "beam_radar.json").read_bytes())
    for stage, data in answer["stages"].items():
        for kind, rec in data["arms"].items():
            target = {
                "step": [31 / 32, 1, 1, 1],
                "both": [33 / 32, 17 / 16, 15 / 16, 9 / 8],
                "shear": [1, 1, 1 + 2**-20, 1],
            }.get(kind, [1] * 4)
            for i, ((lo, hi), value) in enumerate(
                zip(rec["step_then_inverse_area_012"], target, strict=True)
            ):
                assert lo < value < hi
                assert max(value - lo, hi - value) < (4.7e-8 if i == 0 else 7.8e-8)
        trials = data["contrasts"]
        for left, right in b.PAIRS:
            r, p = b.read(DOC["trials"][stage][left])
            s, q = b.read(DOC["trials"][stage][right])
            u, v = p[0] * p[2], q[0] * q[2]
            # The constant-load hypothesis may take either preparation
            # as reference. Vary the final step and all local weights.
            L = b.div(s["P"] - s["D"], v)

            def size(interval):
                return max(abs(interval.lo), abs(interval.hi))

            assert size(L) < F(26, 10**6)
            assert size(u - v) < F(251, 10**9)
            assert size(r["D"] - s["D"]) < F(63, 10**12)
            prediction = (r["D"] - s["D"]) + (u - v) * L
            assert size(prediction) < F(7, 10**11)
            measured = r["P"] - s["P"]
            unresolved = left == "read+" or (stage == "HG" and left == "hidden+")
            assert b.overlaps(measured, prediction) == unresolved
            if not unresolved:
                assert min(abs(measured.lo), abs(measured.hi)) > F(217, 10**11)
        for key in "PK":
            assert trials["binary+"]["delay"][key][0] > 3.3e-9
            assert trials["ternary+"]["delay"][key][1] < -1.5e-10
            assert trials["selected"]["delay"][key][1] < -2.8e-8
            for pair in ("hidden+", "read+"):
                lo, hi = trials[pair]["delay"][key]
                if stage == "VH" and pair == "hidden+":
                    assert lo > 2.73e-8
                else:
                    assert lo < 0 < hi


def test_gain_and_loss_of_rank():
    d = DOC["trials"]["VH"]["hidden+"]
    transformed = {
        k: [[(3 if k in "AB" else -5) * x + 2 for x in tape] for tape in values]
        for k, values in d.items()
    }
    a, c = b.read(d)
    r, u = b.read(transformed)
    assert all(b.overlaps(x, y) for x, y in zip(c, u, strict=True))
    assert all(b.overlaps(x, r[k]) for k, x in a.items())
    with pytest.raises(ValueError):
        b.infer(b.ONE, b.ONE, b.fixed(F(111, 112)), b.ZERO)
    with pytest.raises(ValueError):
        b.read({**d, "C": d["A"]})
    with pytest.raises(ValueError):
        b.read({**d, "B": [[0, 0, 0]] * 4})
