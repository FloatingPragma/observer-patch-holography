"""Predict intrinsic emission changes when the two local materials drive separate records."""

import argparse
import json

import numpy as np

from predict import (
    HERE,
    USB,
    archive_json,
    board_material,
    clock_stream,
    digest,
    gains,
    hand,
    record,
)
from measure import experiment


def census(level, cfg, files):
    gates, sectors, stocks, peers, hashes = board_material(level, cfg, files)
    first, line_rates = clock_stream(gates, sectors, stocks)
    _, duration_rates = clock_stream(gates, sectors, stocks, exclude=first)
    a = np.repeat(np.arange(len(line_rates)), 3)
    b = peers[:, 0]
    p = (gates.ravel() & 15).astype(int)
    q = (gates.ravel() >> 4).astype(int)
    live = (
        (line_rates[a] > 0)
        & (line_rates[b] > 0)
        & (duration_rates[a] > 0)
        & (duration_rates[b] > 0)
    )
    rows = []
    chosen = []
    for sector in (0, 1):
        g = np.array([hand(i, sector)["gamma"] for i in range(12)])
        la = np.array([hand(i, sector)["lam"] for i in range(12)])

        def local(addr, port):
            return (
                np.angle(1 / (1 + 2 * line_rates[addr] * (1 - np.exp(1j * g[port])))),
                np.log1p(2 * duration_rates[addr] * (1 - la[port])),
            )

        wa, ka = local(a, p)
        wb, kb = local(b, q)
        s = np.full(len(a), np.nan)
        Q = s.copy()
        s[live] = wb[live] / wa[live] - 1
        Q[live] = kb[live] / ka[live] / (1 + s[live])
        vis = np.zeros(len(a), bool)
        for u, v in set(zip(p.tolist(), q.tolist())):
            for f in (True, False):
                select = (p == u) & (q == v) & ((a < b) == f)
                vis[select] = gains(int(u), int(v), f, sector, False).min() / 2 >= 0.01
        admitted = live & vis
        red = admitted & (s > 1e-10)
        blue = admitted & (s < -1e-10)
        near = admitted & (s >= 0.95) & (s <= 1.05)

        def describe(x):
            return (
                np.quantile(x, [0, 0.025, 0.25, 0.5, 0.75, 0.975, 1]).tolist()
                if len(x)
                else None
            )

        rows.append(
            dict(
                sector=sector,
                total=len(a),
                complete_clocks=int(live.sum()),
                all_clocks_and_visible=int(admitted.sum()),
                red=int(red.sum()),
                blue=int(blue.sum()),
                near_one=int(near.sum()),
                near_one_Q_quantiles=describe(Q[near]),
                near_one_duration_stretch_quantiles=describe((Q * (1 + s))[near]),
                near_one_fraction_Q_below_one=float(np.mean(Q[near] < 1))
                if near.any()
                else None,
            )
        )
        if level == 2 and near.any():
            j = int(np.flatnonzero(near)[0])
            chosen.append(
                dict(
                    level=level,
                    sector=sector,
                    cell=int(a[j]),
                    peer=int(b[j]),
                    slot=j % 3,
                    source_port=int(p[j]),
                    receiver_port=int(q[j]),
                    forward=bool(a[j] < b[j]),
                    local_drive=[float(line_rates[b[j]]), float(duration_rates[b[j]])],
                    source_drive=[float(line_rates[a[j]]), float(duration_rates[a[j]])],
                    matched=True,
                    two_step=False,
                    expected_s=float(s[j]),
                    expected_Q=float(Q[j]),
                )
            )
    return dict(level=level, raw_files=hashes, counts=rows, held_panels=chosen)


def run():
    cfg = archive_json("protocol.json")
    files = json.loads((USB / "manifest.json").read_text())["files"]
    panels = [census(level, cfg, files) for level in (0, 1, 2, 6)]
    return dict(
        followup_sha256=digest(HERE / "FOLLOWUP.md"),
        reference_tick_probability=0.5,
        quantile_order=[0, 0.025, 0.25, 0.5, 0.75, 0.975, 1],
        populations=panels,
    )


def held():
    j = json.loads((HERE / "environment-predictions.json").read_text())
    rng = np.random.default_rng(19282677)
    rows = []
    for pop in j["populations"]:
        for e in pop["held_panels"]:
            comp = experiment(
                e,
                rng,
                drive=e["source_drive"],
                reference=hand(e["receiver_port"], e["sector"]),
            )
            assert abs(comp["predicted"]["s"] - e["expected_s"]) < 1e-8
            assert abs(comp["predicted"]["Q"] - e["expected_Q"]) < 1e-8
            rows.append(comp)
    return dict(
        prediction_sha256=digest(HERE / "environment-predictions.json"), panels=rows
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    cli.add_argument("--held", action="store_true")
    opt = cli.parse_args()
    record(
        "environment-detectors.json" if opt.held else "environment-predictions.json",
        held() if opt.held else run(),
        opt.write,
    )
    print(
        "Verified the separate local materials against the declared formation routes."
    )
