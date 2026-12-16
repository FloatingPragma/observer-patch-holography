"""Check seat-only inversion against the actual exchanges and a conjugate rival."""

import json
from math import pi

import numpy as np

from . import seat_sign as s


def test_intervals():
    def compare(x, y):
        if isinstance(x, dict):
            assert x.keys() == y.keys()
            for k in x:
                compare(x[k], y[k])
        elif isinstance(x, list):
            for a, b in zip(x, y, strict=True):
                compare(a, b)
        elif isinstance(x, float):
            assert abs(x - y) < 1e-10
        else:
            assert x == y

    table = json.loads(s.OUT.read_bytes())
    compare(s.report(), table)
    inputs = json.loads(s.tc.eg.INPUT.read_bytes())
    for path, arm in zip(table["paths"], inputs["arms"], strict=True):
        for kind in ("native", "screened", "outer_fee"):
            lo, hi = path[kind]["chi_over_g"]
            assert 0.01178916 < lo < 1 / (27 * pi) < hi < 0.01178935
            for row, (_, _, n) in zip(path[kind]["rows"], arm["hits"], strict=True):
                f = row["f"]
                expected = 1 - f / 3 if kind == "screened" else 1
                lo, hi = row["relative"]
                assert expected - 0.00008 < lo < expected < hi < expected + 0.00008
                for i, v in enumerate(row["estimates"]):
                    assert v["margin"][0] > 0.054
                    assert min(abs(x) for x in v["gain"]) > 0.962
                    assert v["centre_hop"][0] > 0.49 and v["outer_hop"][0] > 0.49
                    d = (
                        6 * f + 9 + 18 * i - (6 * f * i if kind == "screened" else 0)
                    ) / 108
                    assert v["signed"][0] < 2 * d / pi < v["signed"][1]
                    if i == 0:
                        assert abs(sum(v["odd"]) / 2 - n / inputs["copies"]) < 7.664e-6


def test_other_inputs_and_meter_destruction():
    # Four linearly independent densities in the selected two-placement space.
    arm = json.loads(s.tc.eg.INPUT.read_bytes())["arms"][0]
    for f in (-3, -2, -1, 0):
        ap = s.apparatus(arm, f)
        for at in (1, 3):
            raw = s.records(ap, at)

            def estimate(x):
                rates = np.array(
                    [
                        [s.route(ap, at, False, i, j, x)[1][1] for j in (0, 1)]
                        for i in (0, 1)
                    ]
                )
                return s.odd_rate(at, raw, float(np.vdot(x, x).real), rates)

            for x in ((1, 0), (0, 1), (0.5, 0.5), (0.5, 0.5j), (0.2 + 0.1j, -0.7j)):
                assert abs(estimate(x) - abs(x[0] - x[1]) ** 2 / 2) < 2e-14
            # Distinguishing 01 vs 02 (or 13 vs 23) erases the even fringe.
            assert abs(estimate((0.5, 0)) + estimate((0, 0.5)) - 0.25) < 2e-14


def test_outer_swap_breaks_price_reversal():
    arm = json.loads(s.tc.eg.INPUT.read_bytes())["arms"][0]
    for f in (-3, -2, -1, 0):
        ap = s.apparatus(arm, f)
        rev = s.apparatus(arm, f, mirror=True)
        for at in (1, 3):
            for i in (0, 1):
                for j in (0, 1):
                    np.testing.assert_allclose(
                        s.route(ap, at, False, i, j),
                        s.route(rev, at, False, i, j),
                        rtol=0,
                        atol=2e-14,
                    )
            a, b = s.records(ap, at), s.records(rev, at)
            assert a["rows"][1]["mixed"] - b["rows"][1]["mixed"] > 0.059
            odd = float(s.decode(at, a, 0)["odd"])
            opposite = float(s.decode(at, b, 0)["odd"])
            assert abs(odd + opposite - a["flag"]) < 2e-14
            assert abs(odd - opposite) > 0.006


def test_centre_only_longer_return():
    # Resolve both outer seats just before the last O on the control.
    # Within each block the parity ambiguity survives.
    def dephased(ap):
        names, v, c, o, swap, _ = ap
        x = c @ v
        assert abs(sum(abs(x[s.block(1, names)]) ** 2) - 1) < 2e-14
        before = c @ (o @ x)[swap]
        total = 0.0
        for label in ((0, 0), (0, 1), (1, 0), (1, 1)):
            retain = np.array([(int(0 in z), int(3 in z)) == label for z in names])
            end = o @ (before * retain)
            total += sum(abs(w) ** 2 for z, w in zip(names, end, strict=True) if 2 in z)
        return total

    for arm in json.loads(s.tc.eg.INPUT.read_bytes())["arms"]:
        for f, delta in zip(
            range(-3, 1),
            (-0.51555893994, -0.53313084338, -0.54842906493, -0.56135458583),
            strict=True,
        ):
            ap = s.apparatus(arm, f)
            rev = s.apparatus(arm, f, mirror=True)
            assert abs(s.longer(ap) - s.longer(rev) - delta) < 1e-10
            assert abs(dephased(ap) - dephased(rev)) < 2e-14
