"""Test a nonlinear local light detector with equal-energy sources of opposite sign."""

import json
import subprocess
from pathlib import Path
from fractions import Fraction as Q
from itertools import product
from ..neutral_field_source.experiment import (
    APPOINTMENTS,
    clock_panel,
    electric_storage,
)
from ...row_29.spatial_carrier import source, prepare_wave
from ...row_29.finite_pulse import STEP
from ..signed_loop import choose_layout, check_mount, require


def intensity_read(archive):
    chart, keys, direction, _, wire = choose_layout(archive)
    extract = check_mount(archive, wire)
    idle, stocks, routes, _ = source(chart)
    heads = direction[:2]
    traces = {}
    energies = {}
    for background, probe in product((-1, 0, 1), repeat=2):
        field = prepare_wave(
            chart, idle, stocks, routes, {keys[-1]: background, keys[0]: probe}
        )
        if not probe:
            energies[str(background)] = str(
                electric_storage(field, chart.edges)
                - electric_storage(idle, chart.edges)
            )
        records = []
        for t in range(len(APPOINTMENTS)):
            records.append([Q(field.read(*edge)) for edge in heads])
            if t + 1 < len(APPOINTMENTS):
                field.step(STEP)
        traces[background, probe] = records
    require(
        energies == {"-1": "27", "0": "0", "1": "27"},
        "Source reversal changes the stored energy",
    )

    native_paths = []
    for key in (keys[-1], keys[0]):
        approach, ring = routes[key]
        native_paths.append([*approach, *ring[1:], ring[0], *reversed(approach[:-1])])
    active = {
        tuple(sorted((a, b)))
        for route in native_paths
        for a, b in zip(route, route[1:])
    }
    for face in chart.faces.values():
        active.update(
            tuple(sorted((a, b)))
            for a, b in zip(face, (*face[1:], face[0]), strict=True)
        )
    edges = sorted(active)
    job = {
        "heads": heads,
        "faces": list(chart.faces.values()),
        "edges": edges,
        "routes": native_paths,
        "appointments": len(APPOINTMENTS),
        "stocks": [(a, stocks[a]) for a in sorted({a for e in edges for a in e})],
        "initial": [[a, b, str(idle.read(a, b))] for a, b in edges],
    }
    cross = json.loads(
        subprocess.check_output(
            ["node", str(Path(__file__).with_name("collider.mjs"))],
            input=json.dumps(job),
            text=True,
        )
    )
    require(
        all(
            cross["traces"][f"{a},{b}"] == [list(map(str, r)) for r in panel]
            for (a, b), panel in traces.items()
        ),
        "Native Wasm and rational detector disagree",
    )

    def power(bg, probe, t, head):
        return traces[bg, probe][t][head] ** 2 / 2

    # Calibrate the trigger to half the first ordinary tag's excess intensity.
    # A separate no-probe copy supplies the source's dark signal for each sign.
    def dark(bg, t, h):
        return power(bg, 0, t, h)

    trigger_head = 1  # Remote from the tagged launch. Its first possible tag is at appointment one.
    require(
        all(
            traces[bg, probe][0][trigger_head] == traces[bg, 0][0][trigger_head]
            for bg, probe in traces
        ),
        "Tag already at receiver before free release",
    )
    threshold = (power(0, 1, 1, trigger_head) - dark(0, 1, trigger_head)) / 2
    require(threshold > 0, "No ordinary first-pass calibration")
    arrivals = {}
    for bg in (-1, 0, 1):
        for probe in (-1, 1):
            seen = next(
                (
                    t
                    for t in range(len(APPOINTMENTS))
                    if power(bg, probe, t, trigger_head) - dark(bg, t, trigger_head)
                    >= threshold
                ),
                None,
            )
            arrivals[f"{bg},{probe}"] = seen
    bins = []
    ordinary = []
    for bg in (-1, 0, 1):
        mean = []
        for t in range(len(APPOINTMENTS)):
            row = []
            for h in range(len(heads)):
                ip = power(bg, 1, t, h) - dark(bg, t, h)
                im = power(bg, -1, t, h) - dark(bg, t, h)
                row.append((ip + im) / 2)
            mean.append(row)
        if bg == -1:
            ordinary = mean
        require(mean == ordinary, "Phase-balanced tag has a source-dependent shift")
        bins.append(
            [str(power(bg, 1, 1, h) - dark(bg, 1, h)) for h in range(len(heads))]
        )
    require(len(set(arrivals.values())) > 1, "Threshold cannot resolve interference")
    # Withhold the tag for a real extra field update in Wasm. The background
    # continues evolving. A phase-even time shift must survive subtraction.
    delayed_crossings = {}
    for bg in (-1, 1):
        positive = cross["delayed"][f"{bg},1"]
        negative = cross["delayed"][f"{bg},-1"]
        balanced = [
            [
                (Q(p) ** 2 + Q(m) ** 2) / 4 - dark(bg, t, h)
                for h, (p, m) in enumerate(zip(pr, mr, strict=True))
            ]
            for t, (pr, mr) in enumerate(zip(positive, negative, strict=True))
        ]
        require(
            balanced == [[Q(0)] * len(heads), *ordinary[:-1]],
            "Reversing the probe removes a real launch delay",
        )
        delayed_crossings[str(bg)] = next(
            i for i, p in enumerate(balanced) if p[trigger_head] >= threshold
        )
    require(
        set(delayed_crossings.values()) == {2},
        "Held tag did not arrive one appointment later",
    )
    clock = {}
    for i, t in enumerate(sorted({v for v in arrivals.values() if v is not None})):
        hand = clock_panel(APPOINTMENTS[: t + 1], 600 + i)
        clock[t] = {
            "fast": hand["elapsed_low_high"][1],
            "half_width": hand["simultaneous_error_per_hand"][1],
            "quadrature_hits": hand["quadrature_hits"],
        }
    return {
        "authenticated_extract": extract,
        "native_wasm_sha256": cross["wasm"],
        "heads": heads,
        "threshold_seam": heads[trigger_head],
        "source_energy_by_right_tour_sign": energies,
        "threshold_in_electric_energy": str(threshold),
        "first_crossing_by_background_and_probe": arrivals,
        "first_appointment_two_heads_positive_probe_by_background": bins,
        "local_trigger_clock": clock,
        "balanced_trigger_withheld_one_update": delayed_crossings,
        "phase_balanced_records_all_source_settings": [
            list(map(str, r)) for r in ordinary
        ],
        "common_appointments": len(ordinary),
    }
