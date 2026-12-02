"""Repeat the booked charge switch over eight fixed seed preparations on Level 2."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import numpy as np

from ....experiments.neutral_current.native_preparation import build_table
from ...particles.source_intervention import journals
from .switch import HERE, V3, SwitchedSource, eligible, file_hash, require


SEEDS = range(2026120201, 2026120209)


def sample_source(
    native, graph, reverse, ports, seed, original, source, medium, exe, work
):
    geometry = SimpleNamespace(graph=graph, reverse=reverse)
    partner = int(graph[source, original[source, 3]])
    receiver = int(graph[source, original[source, 23]])
    reverse_slot = int(reverse[source, original[source, 23]])
    settings = np.full((len(graph), 4), -1, dtype=np.int16)
    if medium == "one_formed_pair":
        settings[:, 0] = 1
        settings[[source, partner], 0] = original[[source, partner], 0]
    settings[source, 1] = 0
    off, on, sham = (
        native.run(graph, reverse, ports, seed, settings, source, z) for z in (1, 0, 1)
    )
    for arm in (off, on, sham):
        require(
            arm[source, 22] == 1
            and arm[source, 2] == 2
            and arm[source, 3] == original[source, 3]
            and arm[source, 23] == original[source, 23],
            "Original stock or route lost",
        )
        require(
            arm[receiver, 37 + reverse_slot]
            == 16 + 2 * (arm[source, 35] & 1) + (arm[source, 36] & 1),
            "Native source and received copy differ",
        )
    h_off, h_on, h_sham = (
        journals(geometry, arm, exe, work)[0] for arm in (off, on, sham)
    )
    kept = h_off[:, source] != 65535
    hops = h_off[:, source] >> 4
    direct = int(hops[receiver]) == 1
    require(direct, "Receiver outside the first enrolled shell")
    distant = kept & (hops > 1)
    changed = np.any(off != on, axis=1)
    sham_changed = np.any(off != sham, axis=1)
    sham_journals = np.any(h_off != h_sham, axis=1)
    require(
        not np.any(sham_changed) and not np.any(sham_journals),
        "True same-setting sham differs",
    )
    return {
        "medium": medium,
        "repair_formed_pairs": int(np.count_nonzero(off[:, 2] == 2) // 2),
        "direct_receiver_words_neutral_charged": [
            int(arm[receiver, 37 + reverse_slot]) for arm in (off, on)
        ],
        "charge_control_passed": bool(
            (off[receiver, 37 + reverse_slot] & 1) == 1
            and (on[receiver, 37 + reverse_slot] & 1) == 0
        ),
        "maximum_tested_enrolled_distance": int(hops[kept].max()),
        "reachable_observers_beyond_one_hop": int(distant.sum()),
        "distant_observers_with_changed_material_reading": int(
            np.count_nonzero(changed & distant)
        ),
        "changed_material_owners": np.flatnonzero(changed).tolist(),
        "changed_complete_journals": int(np.any(h_off != h_on, axis=1).sum()),
        "sham_changed_material_owners": int(sham_changed.sum()),
        "sham_changed_complete_journals": int(sham_journals.sum()),
    }


def experiment(work, table):
    sphere = next(
        r
        for r in json.loads((V3 / "runs/manifest.json").read_text())["runs"]
        if r["level"] == 2
    )
    archive = V3 / "runs" / sphere["archive"]
    require(
        file_hash(archive) == sphere["archive_sha256"],
        "Deposited wiring archive differs",
    )
    with np.load(archive, allow_pickle=False) as z:
        graph, reverse, ports = [
            np.ascontiguousarray(z[name], dtype=dtype)
            for name, dtype in (
                ("neighbors", "<u4"),
                ("reverse", "u1"),
                ("mouths", "u1"),
            )
        ]
        reference = z["primary_rows"]
    native = SwitchedSource(work, table)
    exe = work / "scheduled"
    subprocess.run(
        ["c++", "-O3", "-std=c++17", V3 / "runs/scheduled.cpp", "-o", exe], check=True
    )
    keep_native = np.full((len(graph), 4), -1, dtype=np.int16)
    require(
        np.array_equal(
            native.run(graph, reverse, ports, sphere["seed"], keep_native, 0, -1),
            reference,
        ),
        "Baseline on original seed differs from deposited material",
    )
    results = []
    for seed in SEEDS:
        rows = native.run(graph, reverse, ports, seed, keep_native, 0, -1)
        selected = eligible(rows, graph)
        sources = []
        for source in map(int, selected):
            backgrounds = [
                sample_source(
                    native, graph, reverse, ports, seed, rows, source, medium, exe, work
                )
                for medium in ("archived_draw_rule", "one_formed_pair")
            ]
            sources.append(
                {
                    "source": source,
                    "receiver": int(graph[source, rows[source, 23]]),
                    "partner": int(graph[source, rows[source, 3]]),
                    "backgrounds": backgrounds,
                }
            )
        crossed = [b for s in sources for b in s["backgrounds"]]
        results.append(
            {
                "seed": seed,
                "native_preparation_sha256": sha256(rows.tobytes()).hexdigest(),
                "eligible_source_count": len(selected),
                "source_background_comparisons": len(crossed),
                "positive_direct_charge_readings": sum(
                    b["charge_control_passed"] for b in crossed
                ),
                "distant_receiver_comparisons": sum(
                    b["reachable_observers_beyond_one_hop"] for b in crossed
                ),
                "changed_distant_material_readings": sum(
                    b["distant_observers_with_changed_material_reading"]
                    for b in crossed
                ),
                "changed_complete_journals": sum(
                    b["changed_complete_journals"] for b in crossed
                ),
                "sources": sources,
            }
        )
    return {
        "level": 2,
        "owners": len(graph),
        "original_wiring_archive_sha256": sphere["archive_sha256"],
        "selection": "All eight preselected seeds, including any empty preparations. Every granted formed source with a distinct third receiver and a native weak-Z analyzer.",
        "runs": results,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--tables", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    with TemporaryDirectory() as folder:
        work = Path(folder)
        result = experiment(work, args.tables or build_table(work))
    serialized = json.dumps(result, indent=2) + "\n"
    if args.verify:
        require(serialized == (HERE / "seeds.json").read_text(), "Seed replay differs")
    else:
        print(serialized, end="")
