"""Exact finite sign histories for the existing neutral six-holder guide."""

import json
from math import log

import numpy as np

from ...openwave.row_26 import moving_ceiling as m

n = m.n
DEN = 40960
MANIFEST = "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07"


def signs(i):
    return n.P[i], n.ID - n.P[i]


def words(table):
    """Axes X, 12, 56, Z, holder 1. Odd signs first. Return exact numerators."""
    answer = np.empty((2,) * 5, dtype=np.int64)
    zero = np.diag([float(w[0] == 0) for w in n.WORDS])
    for idx in np.ndindex(answer.shape):
        x, a, b, z, bit = idx
        op = (
            (zero, n.ID - zero)[bit]
            @ signs(2)[z]
            @ n.B
            @ n.A
            @ n.B
            @ signs(4)[b]
            @ signs(0)[a]
            @ n.A
            @ signs(2)[x]
            @ n.B
        )
        value = (DEN // 20) * np.trace(op @ table @ op.conj().T)
        assert value == round(value.real) and value.real >= 0
        answer[idx] = int(value.real)
    assert answer.sum() == DEN
    return answer


def parity(raw):
    """X, Z, exterior product (+ first)."""
    out = np.zeros((2, 2, 2), dtype=np.int64)
    for x, a, b, z, h in np.ndindex(raw.shape):
        out[x, z, a ^ b] += raw[x, a, b, z, h]
    return out


def register(raw):
    """Supplied variable report. Repeat distinguishes double odd by letter.
    Change reports only the number of odd signs."""
    q = np.zeros(8, dtype=np.int64)
    for x, a, b, z, h in np.ndindex(raw.shape):
        if x == z:
            index = h if a == b == 0 else 1 + 2 * a + b
        else:
            index = 5 + (1 - a) + (1 - b)
        q[index] += raw[x, a, b, z, h]
    return q


def entropy(probs):
    return -sum(float(x) * log(float(x)) for x in probs.flat if x)


def describe(raw):
    counts = parity(raw)
    p = counts / DEN
    inner = p.sum(axis=2)
    j = float((inner * np.log(np.count_nonzero(counts, axis=2))).sum())
    return {
        "numerators_X_Z_product": counts.tolist(),
        "repeat_numerator": int(counts[0, 0].sum() + counts[1, 1].sum()),
        "H_XZ": entropy(inner),
        "H_product_given_XZ": entropy(p) - entropy(inner),
        "mean_log_support": j,
        "deficit_against_log8": log(8) - entropy(inner) - j,
    }


def report():
    data = json.loads(m.INPUTS.read_text())
    assert data["manifest"] == MANIFEST
    minus, plus = [words(m.table(t, 0, 0)) for t in (-1, 1)]
    blank = words(n.ID)
    assert np.array_equal(plus + minus, 2 * blank)
    assert np.array_equal(plus, words(m.table(1, 1, -1)))
    assert blank.min() > 0
    ref = register(6 * blank + plus - blank)
    assert ref.min() > 0 and ref[:5].sum() * 8 == 5 * 6 * DEN
    return {
        "release": "20261203-electric-seams-v1",
        "manifest": MANIFEST,
        "holders": {s["entry"]: s["owners"] for s in data["sources"]},
        "counts": "34 odd X at 1, 12 and 56 signs at 2, 34 odd Z and optional 1 label at 5",
        "axis_orders": "X,Z odd first. Exterior product positive first",
        "denominator": DEN,
        "plus": describe(plus),
        "blank": describe(blank),
        "minus": describe(minus),
        "half_jump": 3 * log(2) / 20,
        "variable_report_at_t_one_sixth": {
            "denominator": 6 * DEN,
            "first_five_repeat_then_three_change": ref.tolist(),
            "slope_log_count": 3 * log(5 / 3) / 160,
            "slope_H_repeat": -3 * log(5 / 3) / 160,
        },
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
