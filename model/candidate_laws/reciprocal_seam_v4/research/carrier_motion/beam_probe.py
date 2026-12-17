"""Predict D's complete delayed return from the four source comparisons at mark 2.

Use the measured contrasts, then verify the identities on an operator basis.
The companion matrix certificate extends the finite verification to all returns.
"""

import json
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

import sympy as sp

HERE = Path(__file__).parent
RAW = HERE / "beam_probe_rates.json"
SOURCE = HERE.parents[1] / "openwave" / "row_26" / "signed_reply.json"
PIN = "6fef371a213088977a109157eb6f009e8a43f5d75b188547d89603352d068367"
DEN = (256, -480, 432, -264, 135, -81, 42, -24, 8)
J = F(1, 3)


def certificate():
    m = sp.zeros(8)
    m[:7, 1:] = sp.eye(7)
    m[7, :] = -sp.Matrix([DEN[:0:-1]]) / DEN[0]
    p = m**24
    bound = max(sum(abs(q) for q in p.row(i)) for i in range(8))
    assert bound < F(359, 1000)
    return F(bound)


def response(a):
    # a starts at D11. After tracing D only G,H,I and the tag index
    # remain. There are 24 permutations, so 24 consecutive recurrence
    # zeros suffice by Cayley-Hamilton even on the unobserved subspace.
    assert len(a) == 32
    num = [sum(x * y for x, y in zip(DEN, a[j::-1])) for j in range(32)]
    assert not any(num[8:])
    total = sum(num) / sum(DEN)
    first = sum((j + 1) * x for j, x in enumerate(num)) / sum(DEN)
    first -= total * F(sum(j * x for j, x in enumerate(DEN)), sum(DEN))
    # n=1,2,... at D6+5n, relative to D5. Normalize by the physical
    # delayed sum 1/3 even for linear combinations of contrast records.
    return num[:8], total, 3 * total + 15 * first


def delayed(row):
    return [F(x[0]) for x in row["contrast"][1:]]


def source_rows(raw):
    # The auxiliary columns are P/27 on HGI. The three swaps have
    # trace 1/3 and change just their own centred odd rate by -4/9.
    # The imaginary three-cycle has trace zero and chi=-2/9.
    blank = delayed(raw["trials"]["blank"])
    cols = raw["operator_columns_at_two"]
    answer = []
    for a, b, c, d, e, f in zip(
        blank,
        *(delayed(cols[k]) for k in ("GH", "GI", "HI", "even", "odd")),
        strict=True,
    ):
        assert e == (b + c + d) / 3 - 2 * a / 9
        answer.append([a, *[F(-9, 4) * (x - a / 3) for x in (b, c, d)], F(-9, 2) * f])
    return answer


def make():
    assert sha256(RAW.read_bytes()).hexdigest() == PIN
    raw = json.loads(RAW.read_bytes())
    assert sha256(SOURCE.read_bytes()).hexdigest() == raw["signed_reply_sha256"]
    source = json.loads(SOURCE.read_bytes())
    assert raw["manifest_sha256"] == source["manifest_sha256"]
    R = source_rows(raw)
    cols = list(map(response, zip(*R, strict=True)))
    assert [x[1] for x in cols] == [J, 0, 0, 0, 0]
    assert [x[2] for x in cols] == [31, F(5, 32), F(-25, 16), F(95, 32), 20]
    matrix = sp.Matrix([x[1:] for x in R[:4]])
    assert matrix.det() == -F(25, 8388608)
    inverse = matrix.inv()
    assert list(inverse.row(3)) == [-9, -8, 0, 0]
    assert 9 * R[0][0] + 8 * R[1][0] == F(5, 6)
    assert all(any(x[1:4]) for x in R)
    measured = {}
    for arm in source["readings"]:
        family = arm["family"]
        if family == "balanced":
            continue
        p = F(arm["p"])
        label = family + ("-" if p < J else "+")
        chi = -8 * (F(arm["live"]) - F(arm["reset"])) - (F(arm["hi_odd"]) - J) / 2
        assert chi == F(arm["chi"])
        s = (p - J) / 2 if family == "ordinary" else F(0)
        if family == "hidden":
            assert chi == -3 * F(arm["product"])
        measured[label] = [1, s, 0, 0, chi]
    arms = {}
    for name, row in raw["trials"].items():
        a = delayed(row)
        p = measured.get(name, [1, 0, 0, 0, 0])
        assert a == [sum(x * y for x, y in zip(v, p, strict=True)) for v in R]
        assert F(row["contrast"][0][0]) == J
        assert F(row["contrast"][0][2]) == F(1, 6) + (F(row["after_GI_odd"]) - J) / 4
        _, total, delay = response(a)
        chi = F(5, 6) - 9 * a[0] - 8 * a[1]
        assert chi == p[4]
        arms[name] = {
            "H7": row["contrast"][0][2],
            "D11": a[0],
            "D16": a[1],
            "chi": chi,
            "delayed_sum": total,
            "delay_from_D5": delay,
        }
    return {
        "scope": "Transfer of the second colour probe. Zero-frequency delay of the delayed contrasts only, in D writes. No flight time or geometric area.",
        "rates_sha256": PIN,
        "source_sha256": raw["signed_reply_sha256"],
        "manifest_sha256": raw["manifest_sha256"],
        "arms": arms,
        "coefficients": [
            "unit",
            "GH odd minus 1/3",
            "GI odd minus 1/3",
            "HI odd minus 1/3",
            "chi",
        ],
        "first_four_rows": R[:4],
        "inverse_after_blank_subtraction": inverse.tolist(),
        "delay_coefficients": [x[2] for x in cols],
        "denominator_ascending": DEN,
        "numerators_ascending": [x[0] for x in cols],
        "norm_infinity_at_24": certificate(),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, default=str))
