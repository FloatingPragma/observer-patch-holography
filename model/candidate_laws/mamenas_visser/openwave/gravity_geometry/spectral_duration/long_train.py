"""Read a whole spectral period and a whole transient e-fold in independent clock records."""

import argparse
import json
import math

import numpy as np
from predict import HERE, digest, gains, hand, record
from measure import BANK, EPS, boxrat, collection, diff


def crossing(values, target):
    # Observers interpolate unwrapped phase or log attenuation between integer
    # clock stops. The first crossing times of upper/lower curves enclose the
    # crossing of the true interpolated signal on the simultaneous event.
    def first(seq):
        for i, (left, right) in enumerate(zip(seq, seq[1:])):
            if left < target <= right:
                return i + (target - left) / (right - left)
        raise ValueError(
            "A full cycle or e-fold was unobservable within the enrolled stops"
        )

    central, lower, upper = np.array(values).T
    return dict(ticks=first(central), limits=[first(upper), first(lower)])


def trace(rows):
    cal = [diff(pair) for pair in rows["cal"]["0"]]
    baseline = [diff(pair) for pair in rows["duration"]["0"]]
    j = int(np.argmax(np.abs(baseline)))
    phases = []
    losses = []
    previous = None
    for i in range(len(rows["line"])):
        line = [
            boxrat(diff(pair), gain)
            for pair, gain in zip(rows["line"][str(i)], cal, strict=True)
        ]
        z = complex(line[0][0], line[1][0])
        err = math.hypot(*(max(v - lo, hi - v) for v, lo, hi in line))
        if err >= abs(z):
            break
        angle = np.angle(z)
        if previous is not None:
            angle += 2 * math.pi * round((previous - angle) / (2 * math.pi))
        half = math.asin(err / abs(z))
        if previous is not None:
            assert abs(angle - previous) + half + phases[-1][1] < math.pi
        previous = angle
        phases.append((angle, half))
        decay = boxrat(diff(rows["duration"][str(i)][j]), baseline[j])
        if decay[1] > 0:
            losses.append(
                [-math.log(decay[0]), -math.log(decay[2]), -math.log(decay[1])]
            )
    phi0, err0 = phases[0]
    w = [[v - phi0, v - phi0 - e - err0, v - phi0 + e + err0] for v, e in phases]
    return dict(
        period=crossing(w, 2 * math.pi),
        efold=crossing(losses, 1),
        resolved_stops=len(phases),
        terminal_calibration=cal,
        used_duration_quadrature=j,
    )


def divide(x, y):
    return dict(
        ticks=x["ticks"] / y["ticks"],
        limits=[x["limits"][0] / y["limits"][1], x["limits"][1] / y["limits"][0]],
    )


def run():
    forecast = HERE / "native-predictions.json"
    pop = next(
        p for p in json.loads(forecast.read_text())["populations"] if p["level"] == 2
    )
    e = pop["selected_experiments"]["1_near_one"]
    h = hand(e["source_port"], e["sector"])
    gs = gains(e["source_port"], e["receiver_port"], e["forward"], e["sector"], False)
    rng = np.random.default_rng(20261129331)
    raw = [
        collection(h, p, gs, remote, rng, stops=range(41))
        for p, remote in ((e["p_source"], False), (e["p_receiver"], True))
    ]
    a, b = map(trace, raw)
    period = divide(b["period"], a["period"])
    life = divide(b["efold"], a["efold"])
    q = divide(life, period)
    assert q["limits"][0] > 1
    for t, p in ((a, e["p_source"]), (b, e["p_receiver"])):
        mode = 1 / (1 + 0.5 / p * (1 - np.exp(1j * h["gamma"])))
        expected = [2 * np.pi / np.angle(mode), 1 / np.log1p(0.5 / p * (1 - h["lam"]))]
        assert all(
            t[key]["limits"][0] <= v <= t[key]["limits"][1]
            for key, v in zip(["period", "efold"], expected, strict=True)
        )
    return dict(
        prediction_sha256=digest(forecast),
        setup=e,
        trials_per_count=BANK,
        simultaneous_individual_bin_probability_error=EPS,
        local=a,
        distant=b,
        period_stretch=period,
        efold_stretch=life,
        Q=q,
        raw_local=raw[0],
        raw_distant=raw[1],
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    record("whole-period.json", run(), cli.parse_args().write)
    print(
        "Verified the first full phase return and first e-fold from independent local and distant counts."
    )
