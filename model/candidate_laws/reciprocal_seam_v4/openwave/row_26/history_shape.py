"""Full retained histories at either exterior receiver, with the schedule fixed."""

from fractions import Fraction
from itertools import combinations
import json
from math import lcm
from pathlib import Path

from flint import arb, ctx, fmpz_mat
import numpy as np

from . import local_price as lp

OUT = Path(__file__).with_suffix(".json")
GUIDE = OUT.parent.parent / "row_27/guide_scale.json"
SCALE = 10**9


def ball(q):
    return arb(q.numerator) / q.denominator


def rounded(z):
    return int((SCALE * z + arb(1) / 2).floor().unique_fmpz())


def table(site, marks):
    """Exact p0, dF, dR per history. Require the decomposition on the full family."""
    effects = lp.histories(site, marks)
    responses = lp.flat([lp.P[2], 2 * lp.P[1], *effects], 2**20) * lp.matched()
    c, y, *hist = (list(map(int, v)) for v in responses.tolist())
    i, j = next(
        (i, j) for i, j in combinations(range(4), 2) if c[i] * y[j] != y[i] * c[j]
    )
    det = c[i] * y[j] - y[i] * c[j]
    out = []
    for effect, h in zip(effects, hist, strict=True):
        p = Fraction(float(effect.trace().real)) / 20
        a = Fraction(h[i] * y[j] - h[j] * y[i], det)
        b = Fraction(c[i] * h[j] - c[j] * h[i], det)
        assert all(s == a * u + b * v for s, u, v in zip(h, c, y, strict=True))
        if not p:
            assert not effect.any()
        else:
            out.append((p, a, b))
    assert [sum(t) for t in zip(*out, strict=True)] == [1, 0, 0]
    return out


def scores(rows):
    def one(j):
        # A uniform reference within a set of outcomes of equal p0 gives
        # exact zero whenever the change in that set sums to zero.
        groups = {}
        for row in rows:
            p = row[0]
            groups[p] = groups.get(p, 0) + row[j]
        return sum((-ball(p).log() * ball(v) for p, v in groups.items() if v), arb(0))

    return tuple(one(j) for j in range(1, len(rows[0])))


def sources(inputs):
    """Exact F, R and both invisible directions of the site profile."""
    seq = [tuple(4 * int(i in p) for i in range(6)) for p in combinations(range(6), 3)]
    ix = [seq.index(w) for w in lp.WORDS]
    scale = lcm(*(inputs["directions"][k]["denominator"] for k in "FW"))

    def vector(key):
        row = inputs["directions"][key]
        x = np.array(row["numerator"]).reshape(2, 20, 20)[:, ix][:, :, ix]
        return x.reshape(-1) * (scale // row["denominator"])

    f = vector("F")
    cols = fmpz_mat([f.tolist(), (vector("W") - f).tolist()]).transpose()
    profile = lp.flat([lp.P[2], 2 * lp.P[1]], 2)
    assert profile * cols == fmpz_mat([[2 * scale, 0], [0, 2 * scale]])
    kernel, n = (profile * lp.matched()).nullspace()
    assert n == 2
    invisible = (lp.matched() * kernel).transpose().tolist()[:n]
    return scale, fmpz_mat([*cols.transpose().tolist(), *invisible]).transpose()


def inner(site, marks, src):
    scale, vectors = src
    effects = lp.histories(site, marks)
    rows = (lp.flat(effects, 2**20) * vectors).tolist()
    return [
        (
            Fraction(float(e.trace().real)) / 20,
            *(Fraction(int(t), scale * 2**20) for t in row),
        )
        for e, row in zip(effects, rows, strict=True)
        if e.any()
    ]


def tuned(shifts):
    """Cancel the hidden response, then fit each shifted ratio separately."""
    x, y, z = shifts["014"]
    u, v, t = shifts["034"]
    p, q, _ = shifts["124"]
    w = z / (z - t)
    assert 0 < w < 1
    x, y = x + (u - x) * w, y + (v - y) * w
    control = {}
    for name, target in (("half", arb(1) / 2), ("one", arb(1))):
        a = (target * x - y) / (target * x - y + q - target * p)
        assert 0 < a < 1 and x + (p - x) * a > 0
        control[name] = list(map(rounded, ((1 - a) * (1 - w), (1 - a) * w, a)))
    return control


def receipt():
    guide = json.loads(GUIDE.read_text())
    inputs = json.loads(OUT.with_name("offset_inputs.json").read_text())
    assert guide["manifest"] == inputs["manifest"]
    assert guide["entries"]["1235"]["owners"][1:5:3] == [1370901768, 1370899718]
    assert all(
        d["midpoint_fourths"][1:5] == [7, 1, 1, 7] for d in guide["entries"].values()
    )
    out, shifts, hidden = {}, {}, []
    normal = None
    src = sources(inputs)
    with ctx.workdps(55):
        for n in range(1, 6):
            for marks in combinations(range(5), n):
                key = "".join(map(str, marks))
                rows = table(2, marks)
                assert rows == table(5, marks)
                a, b = scores(rows)
                central = inner(3, marks, src)
                assert central == inner(4, marks, src)
                for _, _, _, a0, a1 in central:
                    if a0 or a1:
                        if normal is None:
                            normal = (a0, a1)
                        assert a0 * normal[1] == a1 * normal[0]
                p, q, *null = scores(central)
                x, y = p - a, q - b
                if marks[0] == 0 and marks[-1] == 4:
                    assert any(abs(v) > 0 for v in null)
                    hidden.append(key)
                else:
                    assert all(t[3:] == (0, 0) for t in central)
                    assert all(v.is_zero() for v in null)
                if key in ("01", "23"):
                    # The symmetric crossing interaction is the same from either end.
                    assert rows == [t[:3] for t in central]
                    x, y = arb(0), arb(0)
                assert (x.is_zero() and y.is_zero()) or x * y < 0
                if key not in hidden and not x.is_zero():
                    assert 125 * y + 42 * x < 0
                shifts[key] = x, y, null[int(normal is not None and not normal[0])]
                if key == "013":
                    assert 2 * b > a > b > 0
                    target = b / a
                    fitted = (arb(1) / 4 + arb(3) / 4 / (1 - target)).sqrt()
                    # Add a source-independent lottery over the 01 and 013 instruments.
                    gain = arb(4) / 5
                    w = (gain * a - b) / (
                        (gain + arb(1) / 2) * (arb(7) / 3).log() + gain * a - b
                    )
                    assert 0 < w < 1 and (1 - w) * a - w * (arb(7) / 3).log() > 0
                else:
                    assert (a.is_zero() and b.is_zero()) or a * b < 0
                out[key] = [rounded(a), rounded(b)]
        control = tuned(shifts)
    return dict(
        manifest=guide["manifest"],
        scale=SCALE,
        slopes_FR=out,
        shifts_FR={key: [rounded(x), rounded(y)] for key, (x, y, _) in shifts.items()},
        hidden=hidden,
        lottery_014_034_124=control,
        ratio_013=rounded(target),
        fitted_radius=rounded(fitted),
        weight_01=rounded(w),
    )


if __name__ == "__main__":
    print(json.dumps(receipt(), indent=2))
