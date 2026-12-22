"""Check exact bounds, appointment orders and conditional means independently."""

from fractions import Fraction
import json
from pathlib import Path

import numpy as np
import pytest

from . import forecast as f, packet

REPORT = json.loads(Path(__file__).with_name("forecast.json").read_bytes())


def test_sealed_readings_and_transfer():
    assert f.report() == REPORT
    for arm in ("reply", "thread"):
        source = REPORT[arm]
        for key in ("identify", "transfer"):
            x = source[key]
            assert not x["even"]["empty"]
            assert x["even"]["half"] == (arm == "reply")
            assert x["even"]["zero"] == (arm == "thread")
            assert x["odd"]["empty"] == (arm == "reply")
    s = REPORT["reply"]
    assert all(
        Fraction(s[a]["even"][cut]["exact"]) < Fraction(s[b]["even"][cut]["exact"])
        for a, b, cut in [
            ("transfer", "identify", "lower"),
            ("identify", "transfer", "upper"),
        ]
    )
    assert all(REPORT["first"][k]["loads"] is None for k in packet.KEYS[3:])
    assert REPORT["first"]["1990003"]["loads"]["write"] == 3


def columns(info):
    """Recover contacts by shared corners instead of the simulator chart."""
    pairs = {}
    for i, (a, b, c) in enumerate(info["faces"]):
        for side in [(a, b), (b, c), (c, a)]:
            pairs.setdefault(tuple(sorted(side)), []).append(i)
    return {tuple(pairs[s]): t for t, s in enumerate(sorted(pairs))}


def local(info, edge, loads, h, c, kind, factor):
    """Rank independently at each endpoint in its outward convention."""

    def rank(i, j):
        d = int(loads[i]) - int(loads[j])
        meter = Fraction(float(c[edge[min(i, j), max(i, j)]]))
        if i > j:
            meter = -meter
        # Debit the measured single, with reversed action on a vacancy under odd.
        high = int(loads[i]) + int(loads[j])
        unit = 0 if kind == "thread" else factor
        if kind == "odd" and high == 1:
            unit = -unit
        score = d * meter - abs(d) * (Fraction(1, 2) + unit * int(h[i] + h[j]))
        return score, info["ballots"][j]

    return np.array(
        [
            sorted(ns, key=lambda j: rank(i, j), reverse=True)
            for i, ns in enumerate(info["neighbors"])
        ]
    )


def propagate(loads, lists, words=None):
    """Ready pairs only. Carry each realized fair innovation separately."""
    n = len(loads)
    slot = np.zeros(n, dtype=int)
    channels = np.zeros((n, 1 + 3 * n // 2))
    channels[:, 0] = loads
    for t in range(1, channels.shape[1]):
        ready = {i: int(lists[i, s]) for i, s in enumerate(slot) if s < 3}
        i, j = max((i, j) for i, j in ready.items() if ready.get(j) == i)
        channels[i] = channels[j] = (channels[i] + channels[j]) / 2
        if words is not None:
            w = int(words[i, slot[i]])
            x = w // 3 % 3 - (w // 27 + w // 9 % 3) / 2
            channels[i, t] = x
            channels[j, t] = -x
        slot[[i, j]] += 1
    assert (slot == 3).all()
    return channels


@pytest.mark.parametrize("arm", ("reply", "thread"))
def test_independent_rankings_and_closing_loads(arm):
    for _, info, tape, h in packet.load(control=arm == "thread"):
        edge = columns(info)
        assert edge == f.edges(info)
        code = f.extract(info)
        for t in range(1, len(code)):
            loads = code[t - 1, :, -1].astype(int) // 3 % 3
            c = tape["close"][t - 1]
            curves = f.coefficients(f.edges(info), loads, h[t - 1], c)
            for m in f.MODELS:
                prediction = f.predict(curves, loads, m)
                visits = local(info, edge, loads, h[t - 1], c, m, Fraction(1, 2))
                np.testing.assert_array_equal(prediction[1], visits)
                channels = propagate(loads, visits, code[t] if m == arm else None)
                np.testing.assert_array_equal(prediction[2], channels[:, 0])
                if m == arm:
                    np.testing.assert_array_equal(visits, tape["lab"][t])
                    np.testing.assert_array_equal(
                        channels.sum(1), code[t, :, -1] // 3 % 3
                    )
                    error, var = f.noise(prediction, code[t])
                    np.testing.assert_array_equal(error, channels[:, 1:].sum(1))
                    np.testing.assert_array_equal(var, (channels[:, 1:] ** 2).sum(1))


@pytest.mark.parametrize("arm", ("reply", "thread"))
def test_endpoints_obey_ballot_ties(arm):
    data = list(packet.load(control=arm == "thread"))
    for split, runs in (("identify", data[:3]), ("transfer", data[3:])):
        for mode, model in (("even", "reply"), ("odd", "odd")):
            interval = REPORT[arm][split][mode]
            for cut in ("lower", "upper"):
                bound = interval[cut]
                x = Fraction(bound["exact"])
                if x < 0:
                    continue
                fits = True
                for _, info, tape, h in runs:
                    code = f.extract(info)
                    for t in range(1, len(code)):
                        order = local(
                            info,
                            columns(info),
                            code[t - 1, :, -1] // 3 % 3,
                            h[t - 1],
                            tape["close"][t - 1],
                            model,
                            x,
                        )
                        fits &= np.array_equal(order, tape["lab"][t])
                assert fits == (not interval["empty"] and not bound["strict"])


def test_exact_ballot_and_empty_interval_controls():
    both = [(Fraction(1, 2), 1, 1, False, None), (-Fraction(1, 2), -1, -1, False, None)]
    assert f.interval(both, 1)["half"]
    assert f.interval(both + [(0, 0, 0, True, "reversal")], 1)["empty"]
    assert f.interval(both + [(Fraction(1, 2), 1, 1, True, None)], 1)["empty"]
    assert f.interval([], 1)["upper"] is None


def test_relay_and_matched_openings():
    data = REPORT["relay"]
    assert data["start"] == "1990003"
    a, b = data["reply"], data["thread"]
    for key in ("prior_loads", "prior_signs", "incoming_c", "predicted_at_1"):
        assert a[key] == b[key]
    assert a["prior_signs"][1] == 0 and a["prior_signs"][5] == -1
    assert -0.5 < a["incoming_c"] < 0
    assert a["third"]["1"]["peers"] == b["third"]["1"]["peers"]
    assert a["third"]["5"]["words"][:2] == [52, 68]
    assert b["third"]["5"]["words"] == [40, 40, 52]
    for field in ("closing_1_5", "opening_1_5"):
        assert abs(a[field] - b[field] - 1) < 1e-12
    for key in packet.KEYS[3:]:
        first = REPORT["first"][key]
        assert first["appointments"]["write"] == 2
        assert all(
            first[c] is None for c in ("loads", "hand", "close", "lo", "hi", "rate")
        )
