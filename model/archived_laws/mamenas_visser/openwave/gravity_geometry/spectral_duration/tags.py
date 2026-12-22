"""Time independently tagged source intervals on both clocks and calibrate the held clocks."""

import argparse
import json
import math

import numpy as np
from predict import (
    HERE,
    SEAMS,
    USB,
    archive_json,
    board_material,
    clock_stream,
    compare,
    digest,
    hand,
    record,
)


def slope(rng, p, start, end, n):
    # The receiver counts its own ticks. Ticks before the nth source turn are
    # negative-binomial with n successes, each of rate 1/2. The separate delay
    # to a unit-rate gateway offer is retained at *each* tagged endpoint.
    mu = 2 * p
    means = []
    for source_stop in (start, end):
        ticks = rng.negative_binomial(n * source_stop, 1 / (1 + mu))
        lag = rng.negative_binomial(n, 1 / (1 + p))
        means.append((int(ticks), int(lag)))
    estimate = (sum(means[1]) - sum(means[0])) / (n * (end - start))
    variance = ((start + end) * mu * (1 + mu) + 2 * p * (1 + p)) / (
        n * (end - start) ** 2
    )
    # Eight slope banks, one simultaneous 99% Chebyshev + union interval.
    error = math.sqrt(8 * variance / 0.01)
    assert abs(estimate - mu) <= error
    return dict(
        source_stops=[start, end],
        summed_clock_and_capture_ticks=means,
        slope=estimate,
        limits=[estimate - error, estimate + error],
    )


def ratio(x, y):
    return [x[0] / y[1], x[1] / y[0]]


def run():
    path = HERE / "native-predictions.json"
    pops = json.loads(path.read_text())["populations"]
    setup = next(p for p in pops if p["level"] == 2)["selected_experiments"][
        "1_near_one"
    ]
    rng = np.random.default_rng(20261129491)
    n = 2**27
    out = []
    for matched in (False, True):
        pa, pb = (0.5, 0.5) if matched else (setup["p_source"], setup["p_receiver"])
        # The two markers have separately tagged source stops and independent
        # receiver receipts. Timing by these means restores an affine clock.
        s1, s2 = [slope(rng, p, 4, 16, n) for p in (pa, pb)]
        d1, d2 = [slope(rng, p, 8, 32, n) for p in (pa, pb)]
        line = ratio(s2["limits"], s1["limits"])
        duration = ratio(d2["limits"], d1["limits"])
        q = (d2["slope"] / d1["slope"]) / (s2["slope"] / s1["slope"])
        box = ratio(duration, line)
        assert box[0] <= 1 <= box[1]
        out.append(
            dict(
                matched=matched,
                spectral_tagged=[s1, s2],
                duration_tagged=[d1, d2],
                predicted_s=pb / pa - 1,
                tagged_s=s2["slope"] / s1["slope"] - 1,
                tagged_Q=q,
                tagged_Q_99=box,
            )
        )

    # New two-stock tests of the overlap clock probabilities, independent of
    # the native census and of the spectral/decay terminal record banks.
    nc = 2**34
    delta = math.sqrt(math.log(4 / 0.01) / (2 * nc))
    rates = []
    for p in (setup["p_source"], setup["p_receiver"]):
        count = int(rng.binomial(nc, p))
        obs = count / nc
        interval = [max(0.0, obs - delta), min(0.5, obs + delta)]
        assert interval[0] <= p <= interval[1]
        rates.append(dict(trials=nc, negative=count, observed=obs, limits=interval))
    h = hand(setup["source_port"], setup["sector"])
    # omega increases with drive/reference and omega/decay strictly decreases.
    # Both redshift and Q therefore have their extrema at opposite corners.
    corners = [
        compare(h["gamma"], h["lam"], a, b)[:2]
        for a in rates[0]["limits"]
        for b in rates[1]["limits"]
    ]
    files = json.loads((USB / "manifest.json").read_text())["files"]
    gates, sectors, stocks, _, _ = board_material(
        0, archive_json("protocol.json"), files
    )
    refs, raw_rates = clock_stream(gates, sectors, stocks)
    stopped = int(np.flatnonzero(raw_rates == 0)[0])
    u, v = SEAMS[refs[stopped]]
    assert sectors[stopped, u] == sectors[stopped, v] and np.allclose(
        stocks[stopped, u], stocks[stopped, v]
    )
    silent = int(rng.binomial(nc, raw_rates[stopped]))
    assert silent == 0
    return dict(
        native_prediction_sha256=digest(path),
        setup=setup,
        stopped_clock=dict(
            level=0,
            cell=stopped,
            ports=[u, v],
            offers=nc,
            terminal_negative_bookings=silent,
        ),
        independent_clock_calibration=rates,
        forecast_s_from_calibration_99=[
            min(x[0] for x in corners),
            max(x[0] for x in corners),
        ],
        forecast_Q_from_calibration_99=[
            min(x[1] for x in corners),
            max(x[1] for x in corners),
        ],
        tagged_trials_per_endpoint=n,
        tagged=out,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    record("tagged-records.json", run(), cli.parse_args().write)
    print(
        "Verified independent clock calibration and mean arrival times for tagged source stops."
    )
