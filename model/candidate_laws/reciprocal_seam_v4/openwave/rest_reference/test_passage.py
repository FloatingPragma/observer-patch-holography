"""Independent native visit, scattering, phase and error checks."""

from itertools import product
import json
from pathlib import Path

import numpy as np
import pytest
import sympy as sy

from ...runner import check
from . import passage as p, bandwidth as b, decode_passage as c


def stored(mod):
    return json.loads(Path(mod.__file__).with_suffix(".json").read_bytes())


def test_native():
    for m in (p, c, b):
        check(m.read(), stored(m))


def test_shift_ratio_reporting():
    for row in stored(p)["trials"]:
        dx, dy = row["shifts"]
        ratio = -dy * p.q(1, 0.5 + row["d"]) / dx
        assert row["inferred"] == round(float(ratio), 8)
    # The split control from a second BLAS replay has the same reported ratio.
    assert stored(p)["trials"][6]["inferred"] == round(8.009149246226865, 8)


def test_templates():
    for n in (1, 2):
        loc = p.coordinates(n)
        labels, states, sweeps = p.spin(n, 0.5, 100)
        for j in (0, 25, 40, 65, 80):
            t = labels[j]
            assert abs(sweeps[j] - p.study.phases(n, t)[2]) < 1e-13
            picks = np.arange(0, len(states), max(1, len(states) // 300))
            # Include tight pairs on either parity near the centre.
            near = np.flatnonzero((loc[0] >= 96) & (loc[-1] < 108))
            subset = np.unique(np.r_[picks, near])
            expected = np.array(
                [
                    p.study.amplitude(tuple(int(x[i]) - 100 for x in loc), t)
                    for i in subset
                ]
            )
            scale = (
                states[subset, j][abs(expected).argmax()]
                / expected[abs(expected).argmax()]
            )
            np.testing.assert_allclose(
                states[subset, j], scale * expected, atol=1e-13, rtol=0
            )


def test_open_chain():
    # Independent alternating updates from the host-aligned signal.
    # One sparse source in each rank includes inputs touching both ends.
    rng = np.random.default_rng(715)
    for n in (1, 2, 3):
        coords = p.coordinates(n) if n < 3 else p.indices()
        v = np.zeros(len(coords[0]), complex)
        v[:18] = rng.normal(size=18) + 1j * rng.normal(size=18)
        v[-18:] = rng.normal(size=18) + 1j * rng.normal(size=18)
        v = p.unit(v)
        expected = v.copy()

        def idx(positions):
            return sum(
                [i, i * (i - 1) // 2, i * (i - 1) * (i - 2) // 6][j]
                for j, i in enumerate(positions)
            )

        for start in (0, 1):
            for k in range(start, p.N - 1, 2):
                arr = np.flatnonzero(expected)
                pairs = set()
                for j in arr:
                    word = tuple(x[j] for x in coords)
                    if (k in word) == (k + 1 in word):
                        continue
                    a = sorted(set(word) - {k, k + 1})
                    pairs.add(tuple(idx(sorted([*a, h])) for h in (k, k + 1)))
                for i, j in pairs:
                    d = (expected[i] - expected[j]) * (0.5 + 0.5j)
                    expected[i] -= d
                    expected[j] += d
        np.testing.assert_allclose(p.flight(v, n, 1), expected, atol=2e-14, rtol=0)


def test_contact_and_delays():
    h, k = sy.symbols("h k")

    def w(h):
        return (h - 1 - sy.I) / h

    a = (1 - sy.I) / 2
    c = (1 + sy.I) / 2

    def defect(x, y):
        return sy.factor(w(y) - (a + c * w(x)) * (c + a * w(y)))

    assert sy.simplify(defect(h, h + 1)) == 0
    swap = sy.cancel(-defect(h, k) / defect(k, h))
    assert sy.simplify(swap - (h - k + 1) / (h - k - 1)) == 0
    t, d = sy.symbols("t d", real=True)
    for n in (1, 2, 3, 9):
        start = sy.Rational(1, 2) + sy.I * d
        val = sy.factor(
            sy.prod(
                swap.subs({h: start, k: j - sy.Rational(n, 2)}) for j in range(1, n + 1)
            )
        )
        assert (
            sy.cancel(sy.I * d * (val + 1) / (val - 1) - ((n * n - 1) / 4 - d * d) / n)
            == 0
        )
        for y in (0.4, 0.58, 0.86, 1.0):
            assert abs(complex(val.subs(d, y)) - p.phase(n, y)) < 1e-13
            assert (
                abs(complex((val.diff(d) / val).subs(d, y)) - 1j * p.delay(n, y))
                < 2e-13
            )
        H = -sy.Rational(n, 2) + sy.I * t
        Z = H * (H - sy.I) / ((H + n) * (H + n - sy.I))
        assert sy.simplify(Z.diff(t) / Z + sy.I * p.q(n, t)) == 0


def test_rejected_alternatives():
    data = stored(p)
    result = stored(c)
    assert result["fourth_pass"]
    for row in data["trials"]:
        if row["split"]:
            assert row["inferred"] > 7.9
        elif row["target_size"] == 2:
            assert row["close"][3] > 0.995
            assert row["scattered"]["mismatch"] < 0.001 < row["uncorrected"]["mismatch"]
    assert result["runs"][0]["inferred"]["angle"][1] is None
    with pytest.raises(ValueError):
        c.transform(0.4, [0.5] * 4)
    with pytest.raises(ValueError):
        c.from_positions(0.4, [0.2, 0.7, 0.2, 0.8])
    # The clock cannot enter either collision fit.
    first = [data["trials"][j] for j in (3, 5)]
    with pytest.raises(ValueError):
        b.calibrate(first[::-1])
    data["clock"]["ports"] = [pair[::-1] for pair in data["clock"]["ports"]]
    reversed_clock = c.analyze(data)
    assert reversed_clock["fit"] == result["fit"]
    assert result["clock"] > 1.85
    assert abs(reversed_clock["clock"] + result["clock"]) < 1e-12


def test_bandwidth_fit():
    measured = stored(p)
    rows = [measured["trials"][j] for j in (3, 5)]
    z = np.array([c.angular(r["fringe"]) for r in rows])
    grids = [b.grid(r["d"]) for r in rows]
    output = stored(b)
    limits = output["fit"]["uncertainty"]["phase_interval"]
    assert limits[0] < measured["clock"]["angle"] < limits[1]
    assert stored(c)["fit"]["angle_interval"][0] > limits[1]
    for signs in product([-1, 1], repeat=4):
        inputs = z + 2 * b.ERROR * np.array([complex(*signs[:2]), complex(*signs[2:])])
        (_, t), _, _ = b.fit(inputs, grids)
        assert limits[0] < 4 * np.arctan(t) < limits[1]
    assert max(r["error"] for r in output["source_errors"]) < 0.0007
    fifth = output["checks"][-1]
    assert fifth["d"] == 0.86 and fifth["error"] < 0.000135
    d, w = b.grid(0.86)
    # Re-evaluate the derivative around the actual fitted centre.
    ab = output["fit"]
    r = abs(ab["intercept"] + ab["slope"] * d * d)
    upper = w @ (
        2
        * abs(d)
        * (1 + d * d)
        / (np.maximum(0.0, r - b.RADIUS * (1 + d * d)) ** 2 + d * d)
    )
    assert upper < 4.05
    assert (
        fifth["error"] + upper * ab["uncertainty"]["radius"] + 2 * np.sqrt(2) * b.ERROR
        < 0.002
    )
    assert (
        abs(
            complex(*stored(c)["runs"][-1]["prediction"]["phase"])
            - complex(*fifth["measured"])
        )
        > 0.005
    )
