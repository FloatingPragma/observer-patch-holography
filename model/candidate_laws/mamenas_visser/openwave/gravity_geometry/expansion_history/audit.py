"""Independently check numerical witnesses and return laws from the saved receipts."""

import json
import math
import numpy as np
from formation import BANK, HERE, T
from ranging import read, routes


def forward(h, path, e):
    # Advance probability mass across the route instead of using the backward
    # expectation recursion employed by the reconstruction.
    pending = np.zeros(len(path) + 1)
    pending[0] = 1.0
    cdf = np.zeros(T + 1)
    for t in range(e, T):
        jumps = pending[:-1] * h[t, path]
        pending[:-1] -= jumps
        pending[1:] += jumps
        cdf[t + 1] = pending[-1]
    return cdf


def main():
    radius = math.sqrt(math.log(2 * 3_000_000 / 0.005) / (2 * BANK))
    ranges = json.loads((HERE / "ranging.json").read_text())["populations"]
    waves = json.loads((HERE / "waveforms.json").read_text())["populations"]
    long = json.loads((HERE / "coarse_grain.json").read_text())
    native = json.loads((HERE / "native_emission.json").read_text())["populations"]
    unguided = json.loads((HERE / "native_paths.json").read_text())["populations"]
    for pop, w, n, g in zip(ranges, waves, native, unguided, strict=True):
        d = read(pop["level"], pop["family"])
        hist = d["range_bank"]
        for panel in pop["one_hop_all_shape_test"]:
            for v in (panel["lower_witness"], panel["upper_witness"]):
                a, b = v["stations"]
                edge = np.flatnonzero(
                    np.all(np.sort(d["edges"] // 12, axis=1) == sorted((a, b)), axis=1)
                ).item()
                records = hist[np.array(panel["opportunities"]) - 1, edge] / BANK
                lo = np.maximum(records - radius, 0) * 1.01 - 0.02
                hi = np.minimum(records + radius, 1) * 0.99 + 0.02
                np.testing.assert_allclose(
                    [lo[0] / hi[1], hi[0] / lo[1]], v["allowed_scale_ratio"], rtol=1e-8
                )
        group = routes(d)[1]
        radar = hist / BANK
        clock = np.pad(
            np.cumsum(d["calibrated_clock_counts"] / (4 * 2**30), axis=0),
            ((1, 0), (0, 0)),
        )
        sel = ~group["train"]
        base_return = {
            i: forward(radar, group["edges"][i].tolist() * 2, 2)[-1]
            for i in np.flatnonzero(sel)
        }
        for row in pop["held_echo"]["1"]:
            t = row["epoch"]
            values = []
            for i in np.flatnonzero(sel):
                path = group["edges"][i].tolist() * 2
                c = group["path"][i, 0]
                cdf = forward(radar, path, t)
                if cdf[-1] <= 1 - 1e-7 or base_return[i] <= 1 - 1e-7:
                    continue
                # Restricted proper duration is the integrated survival function
                # weighted by the sender's ordinary local clock increment.
                values.append(float(np.diff(clock[t:, c]) @ (1 - cdf[t:-1])))
            if not values:
                assert row["return_time"] is None
                continue
            assert len(values) == row["return_time"]["count"]
            np.testing.assert_allclose(
                np.mean(values), row["return_time"]["mean"], rtol=1e-8
            )
        for name in ("one_hop_event_checks", "two_hop_event_checks"):
            for event in w[name]:
                hdr = event["arrival_histogram"]
                calc = forward(
                    d["payload_bank"] / BANK, event["path_edges"], event["launch"]
                )
                obs = np.cumsum(hdr) / event["offered"]
                assert sum(hdr) == event["completed"] and event["blank_clicks"] == 0
                np.testing.assert_allclose(
                    max(abs(calc - obs)), event["max_cdf_error"], atol=1e-10
                )
        a = n["arms"]["screened"]
        b = n["arms"]["exposed"]
        assert len(a["selected_addresses"]) + len(b["selected_addresses"]) == len(
            g["source_report"]
        )
        assert len(b["selected_addresses"]) == g["reached_at_least"]["1"]
        assert a["totals"][::2] == [0, 0]
        assert n["resolved_unilateral"] == sum(
            (x["interval"][0] > 0 or x["interval"][1] < 0)
            for x in n["same_receiver_one_sender"]
        )
    epochs = long["launch_epochs"]
    for data in long["panels"].values():
        for arm in data["by_preparation"].values():
            for shell in arm.values():
                assert (
                    shell["training"] + shell["held"] + shell["censored"]
                    == shell["addressed"]
                )
                for chart in shell.get("charts", {}).values():
                    v = np.array(chart["mean_echo_on_held"])
                    for t in (2, 16):
                        np.testing.assert_allclose(
                            v / v[epochs.index(t)],
                            chart[f"ratios_to_epoch{t}"],
                            rtol=2e-8,
                        )
    print(
        "Independent audit passed on gate counts, forward return laws, echo means, source cuts and pooled ratios."
    )


if __name__ == "__main__":
    main()
