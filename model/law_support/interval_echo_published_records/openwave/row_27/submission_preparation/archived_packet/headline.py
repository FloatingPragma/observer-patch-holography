"""Compute finite-distance bending, same-address excess time and clock transfer from tick records."""

import json
from math import pi
from pathlib import Path

HERE = Path(__file__).resolve().parent


def optical_reading(record, tick):
    if (
        record["event"] != "returned"
        or record["matched_blank_mirror_address_ticks"]
        != record["mirror_address_ticks"]
    ):
        raise ValueError("Missing return or wrong blank mirror")
    # The pinned optical acquisition accepts a return within 1e-9 radians of home.
    if abs(record["echo_address_ticks"] * tick) > 1e-9:
        raise ValueError("Echo returned outside the home address aperture")
    bend = (
        sum(
            record[k]
            for k in (
                "emission_angle_ticks",
                "mirror_address_ticks",
                "reception_angle_ticks",
            )
        )
        * tick
        - pi
    )
    delay = (
        record["echo_clock_ticks"] - record["matched_blank_echo_clock_ticks"]
    ) * tick
    return bend, delay


def period_ratio(emitted, received):
    if len(emitted) != 2 or len(received) != 2:
        raise ValueError("Both clocks require two records")
    if emitted[1] <= emitted[0] or received[1] <= received[0]:
        raise ValueError("Both local clock periods must be positive")
    return (emitted[1] - emitted[0]) / (received[1] - received[0])


def compare(data):
    tick = data["angular_and_time_tick"]
    output = {}
    if tick != 2**-44 or set(data["sources"]) != {"blank", "ordinary", "held"}:
        raise ValueError("Wrong tick or missing enrolled source")
    for arm, records in data["sources"].items():
        if [s["local_sine"] for s in records["shots"]] != [0.5, 0.75]:
            raise ValueError("Both registered launch angles are required")
        e, r = records["emitted_inner_ticks"], records["received_outer_ticks"]
        frequency = period_ratio(e, r)
        rows = []
        for shot in records["shots"]:
            bend, delay = optical_reading(shot["reading"], tick)
            for key, measured in (
                ("bending", bend),
                ("delay", delay),
                ("clock_ratio_2_to_4", frequency),
            ):
                lo, hi = shot["forecast"][key]
                if not lo - 4 * tick <= measured <= hi + 4 * tick:
                    raise ValueError(f"{arm}: {key} outside forecast")
            row = dict(
                launch_sine=shot["local_sine"],
                bend_rad=bend,
                excess_return_time=delay,
                radial_frequency_ratio=frequency,
            )
            if arm == "held":
                altered = optical_reading(shot["angular_light_control"], tick)
                if not (
                    altered[0] < shot["forecast"]["bending"][0]
                    and altered[1] < shot["forecast"]["delay"][0]
                ):
                    raise ValueError("Altered light rule was not distinguished")
                row.update(altered_bend=altered[0], altered_delay=altered[1])
            rows.append(row)
        output[arm] = rows
    return output


def beacon(data):
    def round_trip(arm):
        rows = data["readings"][arm]["equal"]
        for shot in rows.values():
            period_ratio(shot["emitted_bins"], shot["received_bins"])
        # With equal clock rates and both legs, the two local epoch offsets cancel.
        return (
            sum(r["received_bins"][0] - r["emitted_bins"][0] for r in rows.values())
            * data["clock_bin"]
        )

    held = data["readings"]["held"]
    bend = (
        sum(r["receiver_bearing_radians"] for r in held["equal"].values())
        + data["beacon_separation_radians"]
        - pi
    )
    ratios = {}
    for direction, r in held["unequal"].items():
        e, ranges = r["emitted_bins"], r["received_bins"]
        ratios[direction] = period_ratio(e, ranges)
    return dict(
        bend_rad=bend,
        excess_return_time=round_trip("held") - round_trip("blank"),
        bin_size=data["clock_bin"],
        frequency_ratios_8_12=ratios,
    )


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                radius_4=compare(json.loads((HERE / "data/results.json").read_text())),
                beacon_120_degrees=beacon(
                    json.loads((HERE / "data/dust-clocks.json").read_text())
                ),
            ),
            indent=2,
        )
    )
