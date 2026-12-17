"""Independent sharp projections, pulse and profile controls."""

import json
from fractions import Fraction as Q
from math import isclose, log, pi

import numpy as np
from flint import ctx

from . import certificate, contrast, mix, read


def test_public_and_source():
    out = json.loads((read.HERE / "mix.json").read_text())
    assert mix.proof() == out
    assert isclose(out["meter"]["exchange_slope"], pi / 48)
    assert out["pool"]["joint_gain"] < 0
    for local in out["pool"]["local"].values():
        assert local["entropy_gain"] > 0 > local["partner_conditional_change"]
    base = read.HERE.parents[1]
    table = json.loads((base / "consensus/public.json").read_text())
    fields = json.loads((base / "stationarity/ceiling.json").read_text())["words"]
    moved = {7: Q(0), 11: Q(0)}
    for i, c in mix.SHIFT.items():
        f, m = fields[i]
        assert f[4] == 3
        for line, n, *_ in table[i].values():
            for k in (7, 11):
                if line[2 * k : 2 * k + 2] == "11":
                    moved[k] += Q(c * n, m)
    assert list(moved.values()) == [Q(1, 12)] * 2


def test_charge_and_return():
    data = json.loads((read.HERE / "contrast.json").read_text())
    assert data == contrast.forecast()
    err = data["tolerance"]

    def shift(rows, arm):
        hits = {Q(t): y for a, t, y in rows if a == arm}
        return (hits[mix.STEP] - hits[-mix.STEP]) / contrast.SHOTS

    z = data["observer_0"]
    for arm in ("cross", "fixed"):
        assert shift(data["terminal_charge"], arm) > 2 * err
        assert abs(shift(z["0"][-1]["counts"], arm)) < 2 * err
    assert shift(z["4"][-1]["counts"], "cross") < -0.001
    assert abs(shift(z["4"][-1]["counts"], "fixed")) < 2 * err


def test_scan():
    saved = json.loads((read.HERE / "scan.json").read_text())
    with ctx.workprec(160):
        run = read.scan()
    for j in ("-4", "4", "0"):
        assert saved["scan"][j]["count"] == run["scan"][j]["count"]
        for mode in ("fitted", "counts"):
            assert not any(run["scan"][j]["count"][mode][-1])
        for arm in ("absent", "transfer"):
            assert np.allclose(
                saved["scan"][j]["archive_pair"][arm],
                run["scan"][j]["archive_pair"][arm],
                atol=1e-12,
                rtol=0,
            )
    assert certificate.proof() == json.loads(
        (read.HERE / "certificate.json").read_text()
    )


def test_first_exit_from_native_gates():
    reg, words, _, _ = read.compare.sharp.replay()
    info, parts = read.settings(reg)
    for i in mix.SHIFT:
        expected = read.measured(info, parts, words[i], -4)
        measured = abs(read.survey.physical(info, words[i], -4)) ** 2
        for k, subset in enumerate(parts):
            outside = sorted(set(range(15)) - set(subset))
            injections = measured[np.ix_(subset, outside)].sum(axis=1)
            op = measured[np.ix_(subset, subset)]
            total = 0
            for n in range(read.HORIZON):
                total += injections.sum()
                assert abs(total - expected[n, k]) < 1e-11
                injections = op @ injections


def test_synthetic_volume():
    # Closed-form flat response outside a compact positive source, with η=1.
    mass, moment = 1 / 8, 1 / 64
    x = np.array(list(map(float, read.RADII)))
    deficit = (mass / 4) * np.log(x) + (moment / 8) / x**2
    # The additive constant encodes the unobserved inner calibration.
    deficit += 0.012
    assert all(np.diff(deficit) > 0)
    assert all(np.diff(np.diff(deficit) / np.diff(np.log(x))) > 0)
    r, t = x[2:4]
    entropy = pi * (mass * r - moment / r)
    assert deficit[3] - deficit[2] >= entropy / (4 * pi * r) * log(t / r)
    assert all(np.diff(0.04 * x * x) > 0)  # a uniform density near the centre
    assert all(np.diff(1 / (4 * pi * x * x)) < 0)  # a constant missing volume fails


def test_same_detector_different_reference():
    from . import archive

    slopes = archive.analyze()
    assert slopes == json.loads((read.HERE / "archive.json").read_text())
    reference = slopes["guarded_reference"]
    assert isclose(reference["fair_input_slope"], log(1.5))
    d = slopes["levels"]["level202-r13952"]
    assert d["forward"]["all"]["stay_move_ready"] == [3803830, 3804968, 9893947]
    for orientation in ("forward", "reverse"):
        for sample in d[orientation].values():
            assert (
                sample["fair_input_slope"] < 0 and sample["empirical_stay_to_ready"] < 0
            )
    for c in (0.25, 1 / 3, d["forward"]["all"]["ready_fraction"]):
        eps = 1e-5

        def h(x):
            return -x * log(x) - (1 - x) * log((1 - x) / 2)

        assert (
            abs((h(c + eps) - h(c - eps)) / (2 * eps) - log((1 - c) / (2 * c))) < 1e-8
        )
