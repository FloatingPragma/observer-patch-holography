"""Retrospective scale transfer from the archived eight-site pulse and two local clocks."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def calculate():
    sources = [
        HERE / "results.json",
        HERE.parent / "native_energy_transfer/results.json",
        HERE.parents[1] / "row_30/native_record/results.json",
    ]
    recoil, emission, guide = [json.loads(f.read_text()) for f in sources]
    panels = {}
    for (label, r), source, (_, geometry) in zip(
        recoil["labs"].items(), emission["labs"], guide["labs"].items(), strict=True
    ):
        b = geometry["0"]
        assert guide["geometry"]["0"]["cells"] == recoil["cycles"]["8"][0]
        g, h = [x["positive_gap_interval_99"] for x in source["gap_calibrations"]]
        energy = [g[0] / h[1], g[1] / h[0]]
        tick = b["clock"]["per_visit"]
        q = b["modes"]["1"]["space"]["q"]
        pulse = b["pulse"]["links_per_visit"]
        momentum = [q[0] * pulse[0] / tick[1], q[1] * pulse[1] / tick[0]]
        factor = [momentum[0] / energy[1], momentum[1] / energy[0]]
        measured = r["board"]["8"]["readouts"]["coherent/0"]
        data = measured["receiver_absolute_index"]["1"]
        highest = 1 + data["rung1_error_99"][1]
        panels[label] = {
            "clock_rung_energy_in_time_units": energy,
            "one_index_pc_in_time_units": momentum,
            "one_index_pc_per_source_rung": factor,
            "one_index_energy_upper_in_rungs": highest,
            "original_starts": measured["original_launches"],
            "one_index_marked_rung1": data["counts_by_rung"][1],
            "upper_m2_in_rung_squared_under_transfer": highest**2 - factor[0] ** 2,
        }
    return {
        "scope": "Retrospective test of a proposed common cyclic rod, material angular time, invariant speed and total-rung energy. The original recoil and archived calibrations predate this transfer.",
        "sources": {
            str(f.relative_to(HERE.parents[5])): sha256(f.read_bytes()).hexdigest()
            for f in sources
        },
        "conservative_joint_coverage_floor": 0.97,
        "labs": panels,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    data = json.dumps(calculate(), indent=2, allow_nan=False) + "\n"
    target = HERE / "chart.json"
    if p.parse_args().write:
        target.write_text(data)
    elif target.read_text() != data:
        raise SystemExit("archived chart comparison changed")
    else:
        print("Reproduced the separate eight-site chart transfer.")
