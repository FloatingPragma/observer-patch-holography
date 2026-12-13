"""Cross-check both preparations with the five-count single and a second clock."""

import json
from math import cos, pi, sin, sqrt
from pathlib import Path

import numpy as np
import pytest

from ....runner import check
from . import dispersion as d

DATA = json.loads(Path(d.__file__).with_suffix(".json").read_bytes())
CLOCKS = json.loads(Path(d.__file__).with_name("weigh.json").read_bytes())


def test_matched_comparison_and_independent_spatial_reading():
    check(d.read(), DATA)
    for run in DATA["backgrounds"]:
        assert abs(run["neutral_two"]-.25) < 1e-13
        scale = run["scale"]
        assert scale["inverse_curvature"][1] < scale["gap_over_speed_squared"][0]
        for row in run["readings"]:
            k = row["milliradians"]/1000
            for fringe in (row["single"]["fringes"], *row["compact"]):
                np.testing.assert_allclose(
                    fringe, [(1+cos(k))/5, (1+sin(k))/5], atol=2e-14, rtol=0
                )
        for result in run["comparisons"]:
            for name in ("single_k", "compact_k"):
                lo, hi = result[name]
                assert lo < result["milliradians"]/1000 < hi
            a, b = result["predicted_single"], result["measured_single"]
            assert max(a[0], b[0]) < min(a[1], b[1])
            lo, hi = result["single_error"]
            assert 0 < lo < hi < 3e-5
            lo, hi = result["compact_error"]
            if run["field"] == -1:
                assert -.3635 < lo < hi < -.3633
            else:
                assert -.0925 < lo < hi < -.0923


def test_single_by_two_turns_and_pair_by_second_reference():
    for run, bank in zip(DATA["backgrounds"], CLOCKS["backgrounds"], strict=True):
        assert bank["field"] == run["field"]
        panels = {p["milliradians"]: p for p in bank["panels"]}

        def half_gap(j):
            # Second interval against separated reports with the same K.
            def ratio(branch):
                a, b = [complex(p-m, q-n) for (p, m), (q, n) in branch["edge_clock"][1:]]
                return b/a

            low, high = map(ratio, panels[j]["branches"])
            return -np.angle(high/low)/2

        g = pi/4
        delta = (6*run["field"]+9)/108
        w = sqrt(g**2+delta**2/4)
        # Three more counts of electric drift than on the two-count guide.
        b = np.exp(.75j*delta)*(cos(w)+.5j*delta*sin(w)/w)
        t = 1j*g*sin(w)/w
        assert abs(abs(t)**4-run["charged_two"]) < 1e-13
        # The determinant is constant. Differentiate half the trace at zero.
        rest = np.real(b**2-t**2)
        lo, hi = run["scale"]["inverse_curvature"]
        assert lo < sqrt(1-rest**2)/abs(t)**2 < hi
        for row in run["readings"]:
            tag = row["milliradians"]
            k = tag/1000
            z = -np.exp(1j*k)
            u = np.array([[b, t/z], [t*z, b.conjugate()]]) @ np.array(
                [[b, t], [t, b.conjugate()]]
            )
            for n, actual in enumerate(row["single"]["returns"], 1):
                power = np.linalg.matrix_power(u, n)
                expected = [abs(np.vdot(r, power @ r))**2/5 for r in d.PROBES]
                np.testing.assert_allclose(actual, expected, rtol=0, atol=2e-14)
            if tag:
                record = next(c for c in run["comparisons"] if c["milliradians"] == tag)
                error = half_gap(tag)**2/(half_gap(0)**2 + .5*k*k)-1
                lo, hi = record["compact_error"]
                assert lo < error < hi


def test_unchanged_writes_without_exchange_and_unresolved_sign():
    with pytest.raises(ValueError, match="spatial"):
        d.gradient([.2, .2])
    for f in (-1, 0):
        device = d.guide.Guide(CLOCKS["layers"], f, g=0)
        a, b = (d.isolated(device, k) for k in (-.02, .02))
        rest = d.isolated(device, 0)
        for lower in (True, False):
            assert d.crossing(device, lower=lower) == 0
        assert d.gradient(a["fringes"])[1] < 0 < d.gradient(b["fringes"])[0]
        for trial in (a, b):
            np.testing.assert_allclose(trial["returns"], rest["returns"], atol=1e-13, rtol=0)
