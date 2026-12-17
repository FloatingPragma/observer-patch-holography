"""A local oscillation inside the charged fork and its directed answers."""

import json
from math import acosh, atanh, cosh, log, sinh, tanh
from pathlib import Path

import numpy as np

from ..chronometry import bins as b

e = b.e
HERE = Path(__file__).resolve().parent
REST = tuple(i for i in b.SCHEDULE if i not in b.PASSIVE)
OUTSIDE = {j: np.array([j in q for _, q in e.STATES]) for j in e.ALL}
PULSE = np.array([[1 - 1j, 1 + 1j], [1 + 1j, 1 - 1j]]) / 2
STOPS = (*range(1, 10), 56)


def direct(gates, v, x, y):
    """All taps on. Stop at first incoming y, removing any wrong turn."""
    count = 0
    for j in b.visits(x) * 8:
        active = gates[j][0]
        if j == y and v[active].sum() > 0:
            assert not v[~active].any()
            return v, count
        count += int(j == x)
        v = b.act(gates[j], v)
        if j in REST:
            v[active & (b.TAG != j + int(x < y))] = 0
    raise AssertionError("missing direct delivery")


def guard(gates, v, y, x):
    """One waiting interval. v stores only the exterior record distribution.
    The incoming neutral position is a dummy index until the final read.
    """
    report = []
    for j in b.visits(y)[1:]:
        if j in (x, y - 1, y + 1):
            report.append(j)
        if abs(j - y) == 1:
            outside = y - 1 if j < y else y + 2
            v = v * OUTSIDE[outside] * (1 - gates[j][2])
        else:
            v = b.act(gates[j], v)
    return v, report


def answer(gates, v, y, x):
    """Start just after measuring the neutral on the incoming side at y."""
    count = 0
    for j in b.visits(y)[1:] + b.visits(y) * 8:
        active = gates[j][0]
        count += int(j == x)
        if j == x and v[active].sum() > 0:
            assert not v[~active].any()
            return float(v.sum()), count
        v = b.act(gates[j], v)
        if j in REST:
            v[active & (b.TAG != j + int(y < x))] = 0
    raise AssertionError("no direct answer")


def arm(gates, v, x, y):
    w, count = direct(gates, v, x, y)
    arrived = float(w.sum())
    w = w * (~OUTSIDE[y]) * (~OUTSIDE[y + 1])
    assert np.all(b.TAG[w > 0] == y + int(x > y))
    pair = float(w.sum())
    assert 0 < pair <= arrived
    stops = {}
    phase = np.array([1, 0], complex)
    record = []
    for n in range(1, max(STOPS) + 1):
        phase = PULSE @ phase
        if n in STOPS:
            # Guard plus a terminal reading on fresh copies. One alternative
            # adds the intermediate position at every comparison.
            mass = float(w.sum())
            assert mass > 0
            returned, extra = answer(gates, w, y, x)
            same = float((phase[0].conjugate() * phase[0]).real)
            when = count - 1 + record.count(x) + extra
            assert record.count(y - 1) == record.count(y + 1) == n - 1
            stops[n] = {
                "guard": mass,
                "same_given_guard": same,
                "reply": returned * same,
                "marked_reply": returned * 0.5,
                "sender_index": when if same else None,
            }
        w, append = guard(gates, w, y, x)
        record.extend(append)
    peak = next(n for n in range(1, 5) if stops[n]["same_given_guard"] == 1)
    assert all(
        stops[t]["same_given_guard"] == stops[t + peak]["same_given_guard"]
        for t in range(1, 6)
    )
    times = [
        stops[i]["sender_index"]
        for i in (1, peak, peak + 1, 2 * peak, 2 * peak + 1, 56)
    ]
    assert times[0] == abs(x - y)
    increments = [times[3] - times[1], times[2] - times[0], times[4] - times[2]]
    assert len(set(increments)) == 1 and times[5] - times[1] == 13 * increments[0]
    return {
        "arrival": arrived,
        "entry": pair,
        "period_local": peak,
        "period_at_sender": increments[0],
        "stops": stops,
    }


def signed(u):
    """Three exact triangular averages of radial sectional curvature on a calibrated optical grid."""
    return [log(u[i - 1] * u[i + 1] / u[i] ** 2) for i in (1, 2, 3)]


def inverse(u):
    """Five positive elapsed readings per unit of marker time. First fit the inner three."""
    assert len(u) == 5 and min(u) > 0
    lo, l, m, r, hi = u
    c = (l + r) / (2 * m)
    if c < 1 or (c == 1 and l != m) or (c > 1 and l * r <= m * m):
        raise ValueError("incompatible with a finite static centre")
    k = acosh(c)
    out = (2 * c * l - m, 2 * c * r - m)
    return {
        "H_optical_step": k,
        "centre": -atanh((r - l) / (2 * m * sinh(k))) / k if k else None,
        "held": out,
        "error": max(abs(lo - out[0]), abs(hi - out[1])),
    }


def tolerance(k, eps0):
    return tanh(k) * tanh((1 - eps0) * k)


def sample_bank(experiments):
    # Aggregate draws of four mutually exclusive outcomes on fresh qualified
    # copies. Sender times are the deterministic support of each direct reply.
    seed = 202612171156
    rng = np.random.default_rng(seed)
    count = 2**27
    records = {}
    for x, row in experiments.items():
        for y, arm in row["markers"].items():
            visits = []
            for n in range(1, 6):
                cut = arm["stops"][n]
                stay = cut["guard"] * cut["same_given_guard"]
                probs = np.array(
                    [
                        cut["reply"],
                        stay - cut["reply"],
                        cut["guard"] - stay,
                        1 - cut["guard"],
                    ]
                )
                assert probs.min() > -1e-14
                values = rng.multinomial(count, probs.clip(min=0)).tolist()
                assert (values[0] > 0) == (n != 2)
                visits.append(values)
            records[f"{x}-{y}"] = visits
    return {
        "seed": seed,
        "copies": count,
        "n_1_to_5_reply_stayed_switched_failed": records,
    }


def table():
    raw = e.archive()
    gates = b.gates(raw["fields_right"])
    previous = json.loads((b.HERE / "readings.json").read_text())
    assert previous["archive"]["manifest"] == raw["manifest"]
    experiments = {}
    for x in (3, 9):
        initial, selection = b.qualify(gates, x)
        measurements = {y: arm(gates, initial, x, y) for y in range(4, 9)}
        assert [
            a["stops"][1]["sender_index"] for a in measurements.values()
        ] == previous["panel"][str(x)]
        units = [a["period_at_sender"] for a in measurements.values()]
        experiments[x] = {
            "sender_guard": selection,
            "markers": measurements,
            "inverse": inverse(units),
            "signed_if_equal_proper_periods": signed(units),
        }
    return {
        "archive": raw,
        "sample": sample_bank(experiments),
        "results": experiments,
        "clock_bound": [
            {
                "H_optical_step": k,
                "period_spread": cosh(2 * k),
                "exact_grid": tolerance(k, 0),
                "half_bin_grid": tolerance(k, 0.5),
            }
            for k in (0.1, 0.2, 0.3)
        ],
    }


if __name__ == "__main__":
    (HERE / "readings.json").write_text(json.dumps(table(), indent=2) + "\n")
