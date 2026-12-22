"""Independently time both lines and both transients on the first joint geometry case."""

import argparse
import json
import numpy as np
from measure import collection, rates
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


def divide(x, y):
    return (x[0] / y[0], [x[1][0] / y[1][1], x[1][1] / y[1][0]])


def run():
    selection = HERE / "geometric-sky.json"
    pop = next(
        p
        for p in json.loads(selection.read_text())["populations"]
        if p["level"] == 6 and p["variant"] == "separate source environments"
    )
    chosen = pop["one_transient_both_lines"][0]["first_example"][0]
    a, b, slot = (chosen[key] for key in ("cell", "peer", "slot"))
    files = json.loads((USB / "manifest.json").read_text())["files"]
    gates, sectors, stocks, peers, _ = board_material(
        6, archive_json("protocol.json"), files
    )
    first, line_drive = clock_stream(gates, sectors, stocks)
    _, dur_drive = clock_stream(gates, sectors, stocks, exclude=first)
    assert peers[a * 3 + slot, 0] == b
    p = int(gates[a, slot]) % 16
    q = int(gates[a, slot]) // 16
    rng = np.random.default_rng(20261129257)
    bank = 2**46
    panels = []
    lines = []
    durations = []
    for sector in (0, 1):
        gs = gains(p, q, a < b, sector, False)
        local = collection(
            hand(q, sector),
            0.5,
            gs,
            False,
            rng,
            line_drive[b],
            dur_drive[b],
            bank_size=bank,
        )
        distant = collection(
            hand(p, sector),
            0.5,
            gs,
            True,
            rng,
            line_drive[a],
            dur_drive[a],
            bank_size=bank,
        )
        lab, remote = rates(local, bank), rates(distant, bank)
        assert lab["visible"] and remote["visible"]

        def read(src, key):
            return (
                (src["rad_per_tick"], src["omega_99"])
                if key == "line"
                else (src["decay_per_tick"], src["decay_99"])
            )

        lines.append(divide(read(lab, "line"), read(remote, "line")))
        durations.append(divide(read(lab, "decay"), read(remote, "decay")))
        panels.append(
            dict(
                sector=sector,
                local=local,
                distant=distant,
                local_rates=lab,
                distant_rates=remote,
            )
        )
    geometry = [divide((1.0, [1.0, 1.0]), line) for line in lines]
    clocks = [[divide(duration, line) for line in lines] for duration in durations]
    for j, pred in enumerate(chosen["geometric_Q"]):
        assert geometry[j][1][0] < pred < geometry[j][1][1] < 1
        assert clocks[0][j][1][0] < chosen["clock_Q"][j] < clocks[0][j][1][1]
    ratio = divide(lines[1], lines[0])
    assert ratio[1][0] > 1
    return dict(
        selection_sha256=digest(selection),
        post_selected=chosen,
        per_bank=bank,
        line_drive_source_and_standard=[float(line_drive[a]), float(line_drive[b])],
        duration_drive_source_and_standard=[float(dur_drive[a]), float(dur_drive[b])],
        geometry_Q=geometry,
        duration_stretch=durations,
        clock_Q_by_common_transient=clocks,
        ratio_of_inferred_line_stretches=ratio,
        panels=panels,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    record("environment-geometry-example.json", run(), cli.parse_args().write)
    print(
        "Verified independent spectral and transient detectors for the first joint geometric example."
    )
