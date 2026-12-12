"""Read the two catalogue turns and compare with the conditional shell test.

The work and one-step duration in the receipts concern circulation. The
numerical electrical coupling and the putative flight assignment are controls.
"""

from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAT = HERE.parent / "catalogue"
WORK = HERE.parents[2] / "row_26/catalogue_source/readings.json"
MANIFEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"


def compare():
    data = json.loads(WORK.read_bytes())
    clock = json.loads((CAT / "record.json").read_bytes())
    third = json.loads((CAT / "unequal/record.json").read_bytes())
    assert clock["source_sha256"] == sha256(WORK.read_bytes()).hexdigest()
    for entry in (data, clock, third):
        assert entry["release"] == "20261203-electric-seams-v1"
        assert entry["run"] == "level202-r7904"
        assert entry["manifest_sha256"] == MANIFEST

    def infer(row, bills):
        x, y, z = [F(r["X"]) for r in row["direct"][:3]]
        turn = (x + z) / (2 * y)
        radius_sq = (1 - turn) / 2
        plus, minus = map(F, bills)
        assert radius_sq == F(row["lam"], 36)
        assert plus + minus == F(row["lam"] * row["N"], 2)
        return radius_sq, (plus + minus) / 2

    outer, inner = data["examples"]
    assert inner["face"] == [77348, 77458] and outer["face"] == [38077, 38078]
    assert third["faces"] == [16875240, 16875241]
    return [
        infer(inner, inner["direct"][0]["work"]),
        infer(outer, outer["direct"][0]["work"]),
        infer(third, third["opening_work"]),
    ]


def predictions(rows):
    def radius(f):
        return (D(f.numerator) / f.denominator).sqrt()

    with localcontext() as context:
        context.prec = 45
        a, b = (radius(r[0]) for r in rows[:2])
        H = 1/a - 1/b
        L = (((1+b)*(1-a))/((1-b)*(1+a))).ln()/2
        margin = 1-b*b-2*(b/a-1)
        # Q=e, alpha=1/137.036 and T=1/3 only for this control.
        gamma = 1/(2*D("137.036"))
        return dict(H=H, L=L, threshold=H*L, margin=margin,
                    apparent_work=3*gamma*H*L,
                    curved_ratio=(1+a*b)*(2-(b-a)/L))


def test_catalogue():
    rows = compare()
    assert rows == [(F(1, 6), 3), (F(7, 36), F(7, 2)), (F(7, 36), F(21, 2))]
    r = predictions(rows)
    assert D("0.64530") < r["margin"] < D("0.64532")
    assert D("0.00725226154340") < r["threshold"] < D("0.00725226154341")
    assert D("0.00007938346") < r["apparent_work"] < D("0.00007938347")
    assert D("1.39296") < r["curved_ratio"] < D("1.39297")


def test_integrals():
    # Independent composite Simpson check in the normalized radius coordinate.
    from math import sqrt

    rows = compare()
    a, b = (sqrt(float(r[0])) for r in rows[:2])
    pred = predictions(rows)
    for tilt in (0, 1):
        def integrate(kernel):
            dx = (b-a)/128
            x = [a+i*dx for i in range(129)]
            y = [(1+tilt*t*t)*kernel(t) for t in x]
            return dx*(y[0]+y[-1]+4*sum(y[1::2])+2*sum(y[2:-1:2]))/3

        product = integrate(lambda t: 1/t**2)*integrate(lambda t: 1/(1-t**2))
        ratio = product/float(pred["threshold"])
        expected = float(pred["curved_ratio"]) if tilt else 1
        assert abs(ratio - expected) < 1e-12


if __name__ == "__main__":
    test_catalogue()
    test_integrals()
    print(compare())
    for key, value in predictions(compare()).items():
        print(key, value)
