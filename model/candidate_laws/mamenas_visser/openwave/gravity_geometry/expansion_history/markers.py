"""Time full spectral cycles and separate lifetime markers on the evolving survey."""

import argparse
import math
import numpy as np
from formation import BANK, FAMILIES, HERE, hand, json_result
from ranging import EPS, TIME_EPS, dist, features, passage, read, routes, times
from long_train import trace
from measure import collection

LABELS = ("first_line", "second_line", "first_duration", "second_duration")
STARTS = (0, 4, 8, 12, 16, 32, 64, 96)


def calibrate():
    rng = np.random.default_rng(202611293981)
    out = {}
    steps = np.zeros((12, 4), int)
    for port in range(12):
        panel = []
        for sector in (0, 1):
            h = hand(port, sector)
            counts = collection(h, None, np.ones((2, 1)), False, rng, stops=range(45))
            obs = trace(counts)
            for label, j in (("period", sector), ("efold", sector + 2)):
                limits = obs[label]["limits"]
                assert math.ceil(limits[0]) == math.ceil(limits[1])
                steps[port, j] = math.ceil(obs[label]["ticks"])
            panel.append(
                dict(
                    period=obs["period"],
                    efold=obs["efold"],
                    zero_stop=[
                        [z["terminal"] for z in pair] for pair in counts["line"]["0"]
                    ],
                )
            )
        out[str(port)] = panel
    return steps, out


def indices(d, group, steps, e, marker):
    src = group["path"][:, 0]
    axis = 1 if marker < 2 else 2
    cumulative = (d["posted_marks"][:, :, axis] >= 4).cumsum(axis=0)
    cumulative = np.vstack((np.zeros((1, cumulative.shape[1]), int), cumulative)).T
    nturn = steps[d["source"][src], marker]
    # Count the first full, actually recorded turn/e-fold after reset.
    crossed = cumulative[src, e:] >= cumulative[src, e, None] + nturn[:, None]
    valid = crossed.any(axis=1)
    return e + np.argmax(crossed, axis=1), valid


def reduced_arrival(h, clock, group, beta):
    receiver = group["path"][:, -1]
    time = clock[receiver]
    u = features(time) @ beta
    z = np.stack((time, u, np.ones_like(time)), axis=2)
    return passage(h, group["edges"], z)


def series(d, group, steps, beta):
    clock = times(d)
    h = d["payload_bank"] / BANK
    arrivals = reduced_arrival(h, clock, group, beta)
    early = reduced_arrival(np.minimum(1, h + EPS), clock, group, beta)
    late = reduced_arrival(np.maximum(0, h - EPS), clock, group, beta)
    addr = np.arange(len(group["path"]))
    src = group["path"][:, 0]
    source_time = clock[src]
    source_u = features(source_time) @ beta
    error = 2 * float(max(beta)) * TIME_EPS
    out = {}
    for j, label in enumerate(LABELS):
        rows = []
        for e in STARTS:
            e2, ended = indices(d, group, steps, e, j)
            return_prob = np.minimum(late[:, e, 2], late[addr, e2, 2])
            mask = ended & (~group["train"]) & (return_prob > 1 - 1e-7)
            du = source_u[addr, e2] - source_u[:, e]
            span = source_time[addr, e2] - source_time[:, e]
            mask &= du > error
            m = addr[mask]
            end = e2[mask]
            arrived = arrivals[m, end] - arrivals[m, e]
            ratio = arrived[:, 1] / du[mask]
            band_low = (early[m, end, 1] - late[m, e, 1] - error) / (du[mask] + error)
            band_high = (late[m, end, 1] - early[m, e, 1] + error) / (du[mask] - error)
            # All time means use the 160-sweep stop. Report its tail probability.
            historic = mask & (e2 < 16)
            if e < 16 and historic.any():
                pr = passage(h[:16], group["edges"], np.ones((len(addr), 17, 1)))[
                    :, :, 0
                ]
                historic &= np.minimum(pr[:, e], pr[addr, np.minimum(e2, 16)]) >= 0.99
            else:
                historic[:] = False
            rows.append(
                dict(
                    epoch=e,
                    started=int((~group["train"]).sum()),
                    resolved=len(m),
                    no_completed_source_interval=int(
                        ((~ended) & (~group["train"])).sum()
                    ),
                    arrival_or_clock_unresolved=int(
                        (ended & (~group["train"]) & (~mask)).sum()
                    ),
                    wholly_first_16_at_99pct_delivery=int(historic.sum()),
                    measured_stretch=dist(arrived[:, 0] / span[mask]),
                    source_length=dist(span[mask]),
                    ratio_in_radar_conformal_time=dist(ratio),
                    excludes_one_pct_with_count_error=int(
                        ((band_low > 1.01) | (band_high < 0.99)).sum()
                    ),
                    max_interval_halfwidth=float(np.max((band_high - band_low) / 2))
                    if len(m)
                    else None,
                )
            )
        out[label] = rows
    return out


def run():
    import json

    steps, local = calibrate()
    ruler = json.loads((HERE / "ranging.json").read_text())
    results = []
    for (level, family), r in zip(FAMILIES, ruler["populations"], strict=True):
        d = read(level, family)
        g = routes(d)
        beta = 1 / np.array(r["scale"])
        cases = {str(k): series(d, group, steps, beta) for k, group in g.items()}
        results.append(dict(level=level, family=family, by_hop=cases))
    return dict(
        steps=steps.tolist(), independent_local_calibrations=local, populations=results
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    json_result("markers.json", run(), cli.parse_args().write)
    print(
        "Verified two calibrated lines and two independent lifetimes at actual emission and receipt times."
    )
