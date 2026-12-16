"""Join six same-release comparison receipts. No collider or mounted files needed."""

import csv
from io import StringIO
import json
from math import atan2
from pathlib import Path

HERE = Path(__file__).parent
OUT = HERE / "mass_table.csv"
MANIFEST = "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07"
PACKET = "aa7c06474db62d280877a5aaf43ad75ffc2694228290f2b88f2907a71526094c"


def load(name):
    return json.loads((HERE / f"{name}.json").read_bytes())


def index(entries):
    by_id = {(r["group"], r["entry"], r["key"]): r for r in entries}
    if len(by_id) != len(entries):
        raise ValueError("duplicate guide and profile")
    return by_id


def rows():
    paths, blind, flow, space, sharp, wait = map(
        load,
        (
            "spatial_inputs",
            "blind_gap",
            "gap_current",
            "spatial_gap",
            "sharp_return",
            "wait_meter",
        ),
    )
    for bank in (paths, blind, flow, space, sharp, wait):
        if (
            bank["manifest"] != MANIFEST
            or bank.get("packet_sha256", bank.get("packet")) != PACKET
        ):
            raise ValueError("source mismatch")
    trials, tilted = index(blind["tests"]), index(space["comparisons"])
    returns = index(sharp["tests"])
    activations = index(wait["tests"])
    output = []
    for source in paths["sources"]:
        sites = source["path"][-8:]
        group, entry = source["group"], source["entry"]
        for setting in source["settings"]:
            f, pattern = setting["f"], setting["pattern"]
            key = f"{pattern}_{f}"
            tag = (group, entry, key)
            trial, tilt = trials.pop(tag), tilted.pop(tag)
            panel, current, profile = (
                blind["panels"][key],
                flow["profiles"][key],
                space["profiles"][key],
            )
            n = panel["period"]
            a, b, c, d = setting["ports"]
            held = trial["held"]
            assert n == trial["n"] == current["period"]
            assert abs(abs(atan2(c - d, a - b)) - held) < 1e-12
            assert (
                abs(held - tilt["held_beat"]) < 1e-12
                and abs(held - current["gap"]) < 1e-12
            )
            assert (
                trial["match"]
                and abs(held - panel["forecast"])
                <= panel["angle_tolerance"] + setting["beat_error"]
            )
            assert profile["accepted"] == tilt["accepted"] == (n == 2)
            local = returns.pop(tag)
            assert local["period"] == n and local["holder"] == sites[4]
            assert abs(local["held"] - held) < 1e-12 and local["error"] < 1e-12
            meter = activations.pop(tag)
            assert (
                meter["left_holder"],
                meter["right_holder"],
                meter["reverse_holder"],
            ) == (sites[0], sites[7], sites[2])
            assert abs(meter["inferred"]["K"] - meter["first_contact"]) < 1e-12
            row = dict(
                group=group,
                entry=entry,
                f=f,
                pattern=pattern,
                profile=key,
                lower_at=source["lower_at"],
                **{f"holder_{j}": h for j, h in enumerate(sites)},
                **{
                    f"field_{j}": v
                    for j, v in enumerate(setting["wire"]["segment_fields"][-7:])
                },
                writes_per_sweep=2,
                period_seats=n,
                reading_class={2: "split_two", 4: "crossing_four", 6: "split_six"}[n],
                forecast_rad_per_sweep=panel["forecast"],
                forecast_tolerance=panel["angle_tolerance"],
                port_a=a,
                port_b=b,
                port_c=c,
                port_d=d,
                held_rad_per_sweep=held,
                port_tolerance=setting["beat_error"],
                half_split_rad_per_sweep=held / 2,
                half_split_tolerance=setting["beat_error"] / 2,
                return_holder=local["holder"],
                **{f"return_{i}": v for i, v in enumerate(local["rates"], 1)},
                return_forecast_rad_per_sweep=local["gap"],
                return_half_gap=local["direct"].get("half_gap", ""),
                return_inverse_curvature=local["direct"].get("inverse_curvature", ""),
                end_orientation=meter["s"],
                hop_01=meter["transfer"],
                left_return_3=meter["left"],
                right_return_3=meter["right"],
                isolated_return_4=meter["reverse"],
                activation_12_rad_per_write=meter["inferred"]["K"],
                activation_01_rad_per_write=meter["first_contact"],
                activation_error=2e-7 if meter["s"] == 1 else 1.5e-6,
                cut_left=sites[n],
                cut_right=sites[n + 1],
                mode_basis="current" if n == 4 else "sweep",
            )
            for label, mode in zip(
                ("mode1", "mode2", "control"),
                [*current["modes"], current["positive_flow"]],
                strict=True,
            ):
                measured = mode["weight"] * (mode["after"] - mode["before"])
                assert abs(measured - mode["current"]) < 1e-12
                for k in ("weight", "before", "after", "current"):
                    row[f"{label}_{k}"] = mode[k]
            for quantity in ("kappa", "length", "half_gap", "mass_term", "inertia"):
                low, high = profile.get("bounds", {}).get(quantity, ("", ""))
                row[f"spatial_{quantity}_lo"] = low
                row[f"spatial_{quantity}_hi"] = high
            row.update(
                mass_eV="", mass_kg="", manifest_sha256=MANIFEST, packet_sha256=PACKET
            )
            output.append(row)
    assert (
        not activations
        and not returns
        and not trials
        and not tilted
        and len(output) == flow["checked"] == 108
    )
    return sorted(output, key=lambda q: (q["group"], q["entry"], q["f"], q["pattern"]))


def render():
    table = rows()
    buf = StringIO(newline="")
    writer = csv.DictWriter(buf, fieldnames=table[0].keys(), lineterminator="\n")
    writer.writeheader()
    writer.writerows(table)
    return buf.getvalue()


if __name__ == "__main__":
    OUT.write_bytes(render().encode("utf-8"))
