"""Infer the two real drive strengths, then unseal their held clock comparisons."""

from collections import Counter
from fractions import Fraction as F
import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parent / "read.py"))
tickets, inventory, signed, received, assay, blind = (
    LAB[k]
    for k in (
        "tickets",
        "inventory",
        "signed",
        "received",
        "target_assay",
        "blind_resident",
    )
)
PREVIOUS = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
CALIBRATION = {7: 1, 11: 0, 14: -1}


def join(*windows):
    sites = set().union(*(w.keys() for w in windows))
    return {s: "".join(w.get(s, "") for w in windows) for s in sites}


def drives(trial, doors, priority, swap=False):
    counts = Counter()
    assert len(trial["slots"]) == 9
    source_slots = [25] * 3 + [7] * 4 if swap else [7] * 4 + [25] * 3
    for raw, source in zip(trial["slots"], source_slots + [5] * 2):
        actual, _ = tickets(raw, doors, priority)
        expected = Counter()
        inputs = received(raw, 8, priority)
        if inputs:
            assert inputs == [source]
            counts[source] += 1
            expected.update((source, n, 0) for n in doors[source])
            destinations = [v for v in doors[8] if actual[8, v, 0]]
            assert len(destinations) == 1
            expected[8, destinations[0], 0] += 1
        payer = received(raw, 5, priority)
        assert payer in ([8], [16])
        if payer == [16]:
            expected.update((16, n, 0) for n in doors[16])
        assert expected == actual
    mark, _ = tickets(trial["mark"], doors, priority)
    assert mark == Counter((0, n, 0) for n in doors[0]) and counts[5] == 2
    assert trial["all"] == join(*trial["slots"], trial["mark"])
    credits = received(trial["all"], 5, priority)
    assert len(credits) == 10 and credits[-1] == 0
    return counts[7] - 2, counts[25] - 2


def return_credit(trial, extra, doors, priority, q, off, after_drive):
    window = trial["science"]
    incoming = received(window, 5, priority)
    assert Counter(incoming) == {8: 1, 16: 12 + extra}
    edges, outward = tickets(window, doors, priority)
    assert edges[25, 8, 0] == 3 and sorted(outward[8]) == [0, 1, 2]
    assert received(window, 8, priority) == [25] * 3
    assert all(b >= 3 for b in bytes.fromhex(window["8"])[:3])
    signal = 1 + incoming.index(8)
    emit = assay(trial["atEmission"], doors, priority, q, off)
    restored = assay(trial["after"], doors, priority, q, off)
    assert restored == after_drive
    assert restored["holding"] == 1 and emit["readyPayee"] == 5
    assert emit["ternary"] == after_drive["ternary"]
    return signal


def mixed(grid, d):
    return F(grid[d, 1] - grid[d, -1] - grid[-d, 1] + grid[-d, -1], 4)


def trace_pairs(trial, priority):
    history = received(trial["all"], 8, priority)
    earlier = Counter()
    counts = {7: 0, 25: 0}
    for payer in history:
        if payer in (7, 25):
            other = 25 if payer == 7 else 7
            counts[other] += earlier[other]
            earlier[payer] += 1
    return counts


def ordered_control(case, doors, priority, q, off):
    forward = {7: {}, 25: {}}
    reverse = {7: {}, 25: {}}
    for name, held in case["otherOrder"].items():
        uv = drives(held, doors, priority, swap=True)
        assert name == f"{uv[0]}/{uv[1]}"
        enrolled = case["trials"][name]
        assert held["postDrive"] == enrolled["postDrive"]
        assert held["standard"] == enrolled["standard"]
        after = assay(held["postDrive"], doors, priority, q, off)
        return_credit(held["standard"], 0, doors, priority, q, off, after)
        for grid, trial in ((forward, enrolled), (reverse, held)):
            for payer, count in trace_pairs(trial, priority).items():
                grid[payer][uv] = count
        assert forward[7][uv] == reverse[25][uv] == (2 + uv[0]) * (2 + uv[1])
        assert forward[25][uv] == reverse[7][uv] == 0
    summary = {}
    for name, grid in (("7first", forward), ("25first", reverse)):
        summary[name] = {}
        for payer, values in grid.items():
            unit, doubled = mixed(values, 1), mixed(values, 2)
            summary[name][str(payer)] = {
                "unit": str(unit),
                "doubled": str(doubled),
                "bilinearComponent": str((unit + doubled) / 3),
            }
    return summary


def evaluate(data, old):
    doors, priority = data["doors"], data["priority"]
    assert doors == old["doors"] and priority == old["priority"]
    _, q, off = inventory(doors)
    all_signs = {}
    for label, case in data["cases"].items():
        assert case["first"] == old["cases"][label]["trials"]["burst3/1"]["science"]
        assert len(received(case["first"], 5, priority)) == 14
        s = blind(case["first"]["5"], priority[5], CALIBRATION)
        first = assay(case["firstEmission"], doors, priority, q, off)
        assert first["ternary"] == s and first["readyPayee"] == 5
        windows = {}
        grids = {"standard": {}, "extraPilot": {}}
        for name, trial in case["trials"].items():
            uv = drives(trial, doors, priority)
            assert uv not in grids["standard"]
            after_drive = assay(trial["postDrive"], doors, priority, q, off)
            assert after_drive["ternary"] == signed(s + sum(uv))
            assert after_drive["holding"] == 1
            readings = {
                "finalTernary": after_drive["ternary"],
                "readyPayee": after_drive["readyPayee"],
            }
            for extra, k in enumerate(grids):
                delay = return_credit(
                    trial[k], extra, doors, priority, q, off, after_drive
                )
                grids[k][uv] = delay
                readings[k] = delay
            # Check the labels only after the strengths were reconstructed from
            # the three senders' and target's matching ordinary receipts.
            assert name == f"{uv[0]}/{uv[1]}"
            windows[name] = readings
        # Compare every bit in the acquired post-drive experiments, including
        # the local words at every participating observer and both funded assays.
        for u in (-2, -1):
            for v in (-1, 0, 1):
                lower = case["trials"][f"{u}/{v}"]
                higher = case["trials"][f"{u + 3}/{v}"]
                for observation in ("postDrive", "standard", "extraPilot"):
                    assert lower[observation] == higher[observation]
        table = {}
        for mode, grid in grids.items():
            assert set(grid) == {(u, v) for u in range(-2, 3) for v in range(-1, 2)}
            enrolled = {uv: y for uv, y in grid.items() if abs(uv[0]) < 2}
            h1 = mixed(enrolled, 1)
            # Freeze the two predictions using the smaller swing alone.
            cyclic, bilinear = -h1, 2 * h1
            h2 = mixed(grid, 2)
            assert h2 == cyclic
            if h1:
                assert h2 != bilinear
            if mode == "standard":
                assert h1 == F(9 * s, 4)
                assert all(
                    y == 10 - 3 * signed(s + u + v) for (u, v), y in grid.items()
                )
            table[mode] = {
                "unit": str(h1),
                "cyclicPrediction": str(cyclic),
                "bilinearPrediction": str(bilinear),
                "doubled": str(h2),
                "bilinearComponent": str((h1 + h2) / 3),
            }
        all_signs[str(s)] = {"trials": windows, "mixed": table}
        if "otherOrder" in case:
            assert s == 1
            all_signs[str(s)]["orderControl"] = ordered_control(
                case, doors, priority, q, off
            )
    # One extra real timing receipt changes neutrality of the unit mixed test.
    assert all_signs["0"]["mixed"]["extraPilot"]["unit"] == "-1/4"
    return all_signs


def check():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    observations = evaluate(data["ordinary"], PREVIOUS["ordinary"])
    assert observations == evaluate(data["reversed"], PREVIOUS["reversed"])
    return {
        "targets": observations,
        "timingTreatments": 90,
        "orderControls": 16,
        "returnReadings": 196,
        "markerCreditAt5": 24,
        "units": "local credits from 5's opening marker to its one target receipt",
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    text = json.dumps(check(), sort_keys=True, indent=2) + "\n"
    path = HERE / "readings.json"
    if sys.argv[1:] == ["--record"]:
        path.write_text(text)
    assert path.read_text() == text
    print(
        "90 two-source treatments plus 16 order controls verified. Doubling reverses the signed timing response. Ordered-pair sensitivity recovered."
    )
