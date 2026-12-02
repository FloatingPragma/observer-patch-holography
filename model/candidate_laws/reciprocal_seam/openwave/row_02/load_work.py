"""Can the reversible sharp-load work meter distinguish the outgoing weak charge?"""

import argparse
from collections import Counter
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from ...v3.thermal_probes.birth.birth import BirthInstrument, build_table, file_hash, require
from ...v3.thermal_probes.work.work_probe import instrument, observed, trial

HERE = Path(__file__).resolve().parent
V3 = HERE.parents[1] / "v3"
BIRTH_RECEIPT = V3 / "thermal_probes/birth/results.json"
BIRTH_SHA256 = "89ddc1577b4198b264e4ae57decb13a8a54166062017572b7c45c68a10742310"


def read_work(rows, graph, source, receiver):
    """Replay one reversible stroke on the terminal source-to-receiver booked seam."""
    history = observed(lambda node: (list(map(int, graph[node])), rows[node]))
    endpoints = [source, receiver]
    loads = tuple(history(node)[1] for node in endpoints)
    # The bond model includes every enrolled edge incident on these two endpoints.
    energy = instrument(history, endpoints)
    pointers = {}
    for model in ("site", "bond"):
        result = trial(loads, ["repair"], energy, model)
        pointers[model] = [result["weight_half_units"][-1], result["secondary_load_excited"]]
    return loads, pointers


def audit_level(native, spec, registered):
    archive = V3 / "runs" / spec["archive"]
    require(file_hash(archive) == spec["archive_sha256"] == registered["complete_history_digest_input"],
            "Archive differs from the registered birth experiment")
    with np.load(archive, allow_pickle=False) as data:
        graph = np.ascontiguousarray(data["neighbors"], dtype="<u4")
        reverse = np.ascontiguousarray(data["reverse"], dtype="u1")
        mouths = np.ascontiguousarray(data["mouths"], dtype="u1")
        original = data["primary_rows"]
    settings = np.full((len(graph), 4), -1, dtype="<i2")
    forms = np.flatnonzero((original[:, 2] == 2) & (original[:, 22] == 1))
    sources = forms[graph[forms, original[forms, 3]] != graph[forms, original[forms, 23]]]
    require(list(map(int, sources)) == [b["active"] for b in registered["births"]],
            "Birth menu differs from the archive")
    histogram = Counter()
    example = None
    for birth in registered["births"]:
        source, held, receiver = (birth[key] for key in ("active", "held", "third"))
        port = original[source, 23]
        back = reverse[source, port]
        require(graph[source, port] == receiver and graph[source, original[source, 3]] == held,
                "Birth or booking route differs")
        settings[source, 1] = 0
        outcomes = []
        charges = []
        for active_upper in (1, 0):
            rows, trace = native.replay(graph, reverse, mouths, spec["seed"], settings,
                                        source, held, active_upper, True)
            # All load and enrollment inputs, including the fixed neighbours of the
            # work meter, must coincide with the original on BOTH controlled arms.
            require(trace[0] == 1 and np.array_equal(rows[:, :29], original[:, :29]),
                    "A primary record or route changed")
            q_received = (int(rows[receiver, 37 + back]) & 1) - 1
            q_held = (int(rows[held, 46]) >> 1) - 1
            joint = int(rows[source, 36])
            require(joint == (q_received + 1) + 2 * (q_held + 1),
                    "Source and recipient disagree")
            charges.append([q_received, q_held])
            outcomes.append(read_work(rows, graph, source, receiver))
        settings[source, 1] = -1
        require(charges == birth["corrected_active_receiver_and_held_Q_over_e"]
                == [[0, -1], [-1, 0]], "Charge switch failed")
        require(outcomes[0] == outcomes[1], "Work response changed across orientations")
        loads, pointers = outcomes[0]
        histogram[tuple(pointers["site"] + pointers["bond"])] += 1
        if spec["level"] == 2 and source == 17:
            example = dict(source=source, receiver=receiver, held=held,
                           charge_receiver_then_held=charges, terminal_source_receiver_loads=list(loads),
                           pointers_in_each_orientation=pointers)
    return dict(level=spec["level"], archive_sha256=spec["archive_sha256"], births=len(sources),
                identical_work_pointers=len(sources), pointer_histogram=[
                    dict(site=list(pair[:2]), bond=list(pair[2:]), bookings=count)
                    for pair, count in sorted(histogram.items())]), example


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    require(file_hash(BIRTH_RECEIPT) == BIRTH_SHA256, "Changed birth receipt")
    registered = json.loads(BIRTH_RECEIPT.read_text())["complete_spheres"]
    specs = json.loads((V3 / "runs/manifest.json").read_text())["runs"]
    require([s["level"] for s in specs] == [r["level"] for r in registered] == [1, 2, 3, 4],
            "Different carrier menu")
    with TemporaryDirectory() as temporary:
        folder = Path(temporary)
        native = BirthInstrument(folder, args.tables or build_table(folder))
        levels = [audit_level(native, spec, record) for spec, record in zip(specs, registered, strict=True)]
    result = dict(birth_receipt_sha256=BIRTH_SHA256,
                  probe="Added work meter replayed after material acquisition on the ordered source, receiver seam. Each orientation starts with reserve 2 half-units and an unexcited secondary load. Pointers give final weight before unloading and secondary-load bit.",
                  preparations="Opposite charge assignments prepared at the same strict birth with identical incoming sharp loads. The original held partner retains the complementary charge.",
                  levels=[level for level, _ in levels],
                  level2_example=next(example for _, example in levels if example))
    serial = json.dumps(result, indent=2) + "\n"
    if args.verify:
        require(serial == (HERE / "load-work.json").read_text(), "Different work receipt")
    else:
        print(serial, end="")


if __name__ == "__main__":
    main()
