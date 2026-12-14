"""Independent forward capture, error propagation and actual hidden waits."""

from fractions import Fraction as F
import json

import numpy as np

from ..row_26.history_check import compare
from . import packet_clock as v

m = v.m
REC = json.loads(v.OUT.read_bytes())


def test_receipt_and_per_direction_margin():
    compare(v.read(), REC, ("reference", "uniform"))
    assert REC["measured_proper_radius"] is None
    for row in REC["packets"]:
        a, b = row["failures"]
        assert a[0] <= 4 and b[0] <= 6
        assert min(a[1], b[1]) > v.UNIT * F(3, 100)
        x = [F(w, v.UNIT) for w in row["reference"]]
        for p in v.WAIT:
            assert v.reject(x, v.delayed(x, p)) is None
        low, high = row["wait_scores"]
        assert low[1] < -0.00024 and high[0] > 0.00024


def test_independent_gain_and_directional_controls():
    # A separate scalar gain for each of the four records also cancels.
    def shape(row, key):
        a, b = row[key][:2]
        e = 3010000
        return F(b - e, a + e), F(b + e, a - e)

    def diff(row):
        a, b = shape(row, "uniform")
        c, d = shape(row, "reference")
        return a - d, b - c

    changes = {(q["sender"], q["receiver"]): diff(q) for q in REC["packets"]}
    for k, (cross, err) in enumerate(REC["cross_and_error"]):
        a, b = changes[k, k + 2]
        c, d = changes[k + 2, k]
        if k == 1:
            assert cross == 0 and a == c and b == d
        else:
            assert abs(cross) - err > 0.006
            assert a - d > F(12, 100) or c - b > F(12, 100)


def test_all_charts_with_actual_delayed_launch():
    # All twelve settings on the left triple, including an outward visit
    # before the reversed launch. Keep the five active for the extra sweep.
    states, gates = m.refs.model()
    for row in REC["packets"]:
        i, j = row["sender"], row["receiver"]
        if {i, j} != {0, 2}:
            continue
        order = np.argsort(m.ROWS[i].ravel())
        loc = m.ROWS[j].ravel()
        for key, rho, hold in (
            ("reference", states[0], 0),
            ("uniform", states[1], 0),
            ("reference", states[0], 2),
        ):
            first = row["launch"]
            for n in range(hold + first):
                op = gates[n % 2]
                rho = op @ rho @ op.conj().T
            rest = sum(rho[np.ix_(r, r)] for r in m.ROWS[i])
            contrast = np.zeros(6)
            for ray in m.v.settings():
                # Subtract the two unconditioned linear trials before flight.
                y = np.kron(ray - m.v.MIXED, rest)[np.ix_(order, order)]
                for t in range(hold, 6):
                    op = gates[(first + t) % 2]
                    y = op @ y @ op.conj().T
                    local = np.trace(
                        y[np.ix_(loc, loc)].reshape(3, 81, 3, 81), axis1=1, axis2=3
                    )
                    contrast[t] += np.trace(ray @ local).real / 8
            predicted = np.array([0, *row[key]]) / v.UNIT
            np.testing.assert_allclose(
                contrast,
                np.r_[np.zeros(hold), predicted[: 6 - hold]],
                atol=1e-10,
                rtol=0,
            )
