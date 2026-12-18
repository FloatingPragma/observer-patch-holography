"""Read one-way marker times before revealing the Arc chart or address order."""

import argparse
import json
from pathlib import Path

import numpy as np

from . import geometry, receive

RESULT = Path(__file__).with_suffix(".json")
SEEDS = (1804, 2804, 3804)


def mark(x, threshold=512):
    """First completed positive crest. The caller labels a rate or a position."""
    x = np.asarray(x, dtype=float)
    if x.ndim != 1 or not np.isfinite(x).all():
        raise ValueError("expected one complete finite station record")
    hits = np.flatnonzero(
        (x[1:-1] >= threshold) & (x[1:-1] > x[:-2]) & (x[1:-1] >= x[2:])
    )
    if not len(hits):
        return None
    index = 1 + int(hits[0])
    a, b, c = x[index - 1 : index + 2]
    offset = (c - a) / (2 * (2 * b - a - c))
    return index + 1, float(offset)


def read_times(tape, source):
    """Neither positions nor hop counts enter the timing readout."""
    bundle = tape["rate"]
    inp = bundle[:, :, 3]
    if np.count_nonzero(inp) != 1 or inp[0, source] <= 0:
        raise ValueError("one positive launch required at the initial source kick")
    out = {}
    for address in range(bundle.shape[1]):
        if address == source:
            continue
        rate = bundle[:, address, 1]
        hit = mark(rate)
        if hit is None:
            raise ValueError(f"unresolved station {address}")
        count, delta = hit
        pos = mark(bundle[:, address, 2], 64)
        out[address] = dict(
            write=count,
            age=count - 0.5 + delta,
            crest=pos[0] if pos else None,
            low=mark(rate, 256),
            high=mark(rate, 1024),
            value=float(rate[count - 1]),
        )
    return out


def station_set(log):
    surface = geometry.chart(log["faces"])
    source = log["faces"][0][0]
    opposite = int(surface.opposite[source])
    sites = np.arange(len(surface.xyz))
    training = (sites % 2 == 0) & (sites != source) & (sites != opposite)
    held = (sites % 2 == 1) & (sites != source) & (sites != opposite)
    angles = np.arccos(np.clip(surface.xyz @ surface.xyz[source], -1, 1))
    owners = {}
    for home, ids in enumerate(log["faces"]):
        for site in ids:
            owners.setdefault(site, home)
    return opposite, sites[training], sites[held], angles, owners


def errors(diff):
    return dict(
        rms=float(np.sqrt(np.mean(diff**2))),
        mean_abs=float(np.abs(diff).mean()),
        worst=float(np.abs(diff).max()),
    )


def pair_order(theta, time, gap):
    # Ignore equal-distance shells, including rounding of angular labels.
    a, b = np.where(theta[:, None] - theta[None, :] > gap + 1e-10)
    return dict(
        gap=gap,
        pairs=len(a),
        reversed=int((time[a] < time[b]).sum()),
        tied=int((time[a] == time[b]).sum()),
    )


def analyze():
    data, receipts, addresses = [], [], None
    for seed in SEEDS:
        log, tape, receipt = receive.both(seed)
        source = log["faces"][0][0]
        if addresses is not None and addresses != log["faces"]:
            raise ValueError("address correspondence changed")
        addresses = log["faces"]
        data.append(read_times(tape, source))
        receipts.append(
            dict(seed=seed, launch=float(tape["rate"][0, source, 3]), **receipt)
        )

    opposite, train, held, angles, owners = station_set(log)

    def collect(row, ids, key="age"):
        return np.array([row[i][key] for i in ids])

    # Only the even stations of the first history train the rate predictions.
    u = angles[train]
    y = collect(data[0], train)
    chord = 2 * np.sin(u / 2)
    slope = float((u @ y) / (u @ u))
    chord_slope = float((chord @ y) / (chord @ chord))
    theta = angles[held]
    # Additional range extrapolation with no equal training angles on the far side.
    near = u <= np.pi / 2 + 1e-10
    far = theta > np.pi / 2 + 1e-10
    near_slope = float((u[near] @ y[near]) / (u[near] @ u[near]))
    pred = slope * theta
    swapped = np.random.default_rng(43).permutation(pred)
    results = []
    for seed, row in zip(SEEDS, data, strict=True):
        v = collect(row, held)
        pos = collect(row, held, "crest")
        op = row[opposite]
        results.append(
            dict(
                seed=seed,
                antipode=dict(
                    site=opposite,
                    home=owners[opposite],
                    rate_write=op["write"],
                    rate_value=op["value"],
                    interpolated_age=op["age"],
                    closing_write=op["crest"],
                    angle_prediction=slope * np.pi,
                ),
                held=errors(v - pred),
                far_from_near=errors(v[far] - near_slope * theta[far]),
                held_without_interpolation=errors(
                    collect(row, held, "write") - 0.5 - pred
                ),
                chord=errors(v - chord_slope * 2 * np.sin(theta / 2)),
                shuffled=errors(v - swapped),
                equal_time=errors(v - y.mean()),
                order=[pair_order(theta, v, d) for d in [0, 0.05, 0.1]],
                rate_threshold_changes={
                    key: sum(
                        a[key] is None or a[key][0] != a["write"] for a in row.values()
                    )
                    for key in ("low", "high")
                },
                minimum_peak=min(a["value"] for a in row.values()),
                missing_closings=int(sum(a["crest"] is None for a in row.values())),
                median_position_lag=float(np.median(pos - v))
                if None not in pos
                else None,
            )
        )
    spreads = np.ptp(np.array([collect(row, held) for row in data]), axis=0)
    # Preserve every station reading and the local owner without the waveforms.
    stations = [
        [
            int(i),
            owners[i],
            round(float(angles[i]), 10),
            *[
                value
                for row in data
                for value in (row[i]["write"], round(row[i]["age"], 6), row[i]["crest"])
            ],
        ]
        for i in sorted(data[0])
    ]
    return dict(
        receipts=receipts,
        source=source,
        training_count=len(train),
        held_count=len(held),
        angular_slope=slope,
        near_slope=near_slope,
        near_train_count=int(near.sum()),
        far_held_count=int(far.sum()),
        chord_slope=chord_slope,
        repeat_range_held=dict(
            median=float(np.median(spreads)),
            p95=float(np.quantile(spreads, 0.95)),
            worst=float(spreads.max()),
        ),
        panels=results,
        columns=["corner", "home", "angle"]
        + [f"{seed}_{v}" for seed in SEEDS for v in ("write", "age", "crest")],
        stations=stations,
    )


if __name__ == "__main__":
    from ..diamonds.compare import verify

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    result = analyze()
    if parser.parse_args().write:
        head = {k: v for k, v in result.items() if k != "stations"}
        rows = ",\n".join(
            "    " + json.dumps(row, allow_nan=False) for row in result["stations"]
        )
        body = json.dumps(head, allow_nan=False, indent=2)[:-2]
        RESULT.write_text(body + ',\n  "stations": [\n' + rows + "\n  ]\n}\n")
    else:
        verify(json.loads(RESULT.read_text()), result)
    for p in result["panels"]:
        print(p["seed"], p["held"], p["antipode"])
