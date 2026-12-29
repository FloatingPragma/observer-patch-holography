"""Audit acquired windows from both parties' compact payment records."""

from collections import Counter
from fractions import Fraction
import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
MODEL = runpy.run_path(str(HERE / "explore.py"))


def expected(near, priority, hands, sources):
    recordings = [bytearray() for _ in near]
    for source in sources:
        payer = source
        while payer < len(near):
            door = hands[payer]
            receiver = near[payer][door]
            hands[payer] = (door + 1) % 3
            recordings[payer].append(door)
            if receiver < len(near):
                recordings[receiver].append(3 + priority[receiver].index(payer))
            payer = receiver
    return list(map(bytes, recordings))


def check_window(records, schedule, near, priority, hands):
    actual = [bytes.fromhex(s) for s in records]
    planned = expected(near, priority, hands, schedule)
    assert [bytes(x & 7 for x in tape) for tape in actual] == planned
    sent, received = Counter(), Counter()
    for u, tape in enumerate(actual):
        for x in tape:
            direction = x & 7
            if direction < 3:
                v = near[u][direction]
                if v < len(near):
                    sent[u, v, x >> 3] += 1
            else:
                received[priority[u][direction - 3], u, x >> 3] += 1
    assert sent == received
    return planned


def main():
    design = json.loads((HERE / "readings.json").read_text())
    records = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    cal = MODEL["MODEL"]["read"]("calibration.json.gz")
    row = next(r for r in cal["openings"] if (r["seed"], r["reverse"]) == (5007, False))
    cold = [bytes.fromhex(w) for w in row["books"]]
    start, near, priority = MODEL["survey"]()
    consumed = set()
    for name, (prep, probe) in design["challenges"].items():
        for k, hub in enumerate(probe):
            key = f"{name}/{k}"
            consumed.add(key)
            run = records[key]
            hands = list(start)
            opening = check_window(
                run["prepTickets"], [*prep, *probe[:k]], near, priority, hands
            )
            measured = check_window(run["tickets"], [hub], near, priority, hands)
            check_window(run["closingTickets"], [hub], near, priority, hands)
            offset = len(cold[hub]) + len(opening[hub])
            assert run["ownAdmissionEntries"] == [offset, offset + len(measured[hub])]
            ticks = sum((x & 7) >= 3 for x in cold[hub] + opening[hub])
            assert run["ownCredits"] == [
                ticks,
                ticks + sum(x >= 3 for x in measured[hub]),
            ]
    assert set(records) == consumed
    for u in range(38):
        assert [j for j, v in enumerate(near[u]) if v >= 38] == ([1] if u >= 32 else [])
    vector = {}
    for name in ("cycle0", "cycle1", "twoStandards1", "mixedCycle"):
        tapes = records[name + "/0"]["prepTickets"][32:38]
        counts = [sum((x & 7) == 1 for x in bytes.fromhex(t)) for t in tapes]
        vector[name] = (sum(counts[::2]), sum(counts[1::2]))
    assert vector == {
        "cycle0": (84, 78),
        "cycle1": (78, 84),
        "twoStandards1": (156, 168),
        "mixedCycle": (240, 246),
    }
    calibrated = {
        k: (Fraction(a + b, 162), Fraction(5 * a - 4 * b, 108))
        for k, (a, b) in vector.items()
    }
    assert calibrated["cycle0"] == (1, 1) and calibrated["cycle1"] == (
        1,
        Fraction(1, 2),
    )
    assert calibrated["twoStandards1"] == (2, 1) and calibrated["mixedCycle"] == (3, 2)

    def credit_gain(name, k):
        start, end = records[f"{name}/{k}"]["ownCredits"]
        return end - start

    latest = [credit_gain(name, 4) for name in ("lateA", "lateB")]
    common = [
        credit_gain(name, 0) for name in ("separate0", "separate1", "joint0", "blank0")
    ]
    assert latest == [0, 1] and common == [4, 0, 1, 1]

    def values(entries):
        return [{"label": label, "value": str(value)} for label, value in entries]

    all_sites_dir = HERE / "all_sites"
    all_sites = runpy.run_path(str(all_sites_dir / "read.py"))["analyze"]()
    assert all_sites == json.loads((all_sites_dir / "readings.json").read_text())
    witness = all_sites["example"]
    null_dir = HERE / "work_null"
    null_reader = runpy.run_path(str(null_dir / "read.py"))
    work_null = null_reader["card"](null_reader["analyze"]())
    assert work_null == json.loads((null_dir / "card.json").read_text())
    target_dir = null_dir / "target"
    target_reader = runpy.run_path(str(target_dir / "read.py"))
    target = target_reader["card"](target_reader["analyze"]())
    assert target == json.loads((target_dir / "card.json").read_text())
    door_dir = HERE / "door_cycle"
    door_reader = runpy.run_path(str(door_dir / "read.py"))
    door_cycle = door_reader["replay_card"](door_reader["audit"]())
    assert door_cycle == json.loads((door_dir / "card.json").read_text())

    balance = runpy.run_path(str(HERE / "event_balance" / "read.py"))
    balance_frame = balance["card"](balance["audit"]())
    calibration = runpy.run_path(str(HERE / "event_balance/local_calibration/check.py"))
    returns = runpy.run_path(str(HERE / "event_balance/return_dates/read.py"))

    turns = runpy.run_path(str(HERE / "event_balance/local_calibration/turns/check.py"))
    working = runpy.run_path(str(HERE / "event_balance/working_return/read.py"))
    portable = runpy.run_path(str(HERE / "event_balance/portable_charge/read.py"))
    ternary = runpy.run_path(str(HERE / "event_balance/portable_charge/ternary/read.py"))
    phase = runpy.run_path(str(HERE / "event_balance/portable_charge/phase/read.py"))
    pickup = runpy.run_path(str(HERE / "event_balance/portable_charge/ternary/pickup/read.py"))
    arrival = runpy.run_path(str(HERE / "signed_exits/arrival/read.py"))
    signed_exits = runpy.run_path(str(HERE / "signed_exits/read.py"))
    release = runpy.run_path(str(HERE / "event_balance/portable_charge/ternary/pickup/release/read.py"))

    print(
        f"{len(consumed)} marked native intervals matched. Both held outlet readings reproduced."
    )
    return {
        "id": "charge-coverage",
        "title": "What does one whole charge calibration cover?",
        "rows": ["OW-01", "OW-12"],
        "preparation": "On the whole Level 0 sphere, compare two sources and then all sites using opening 5007 and collector 40. On the separate Level 202 preparations, price the returned work and compare each relay’s three ready doors.",
        "scope": "Equal native response classes and calibrated outlet counts. An electric calibration on independently isolatable products remains open.",
        "frames": [
            {
                "label": "Find the last distinguishable pair",
                "substrate": "Prepare 5 grants at 0 followed by 6 or 72 at 1. On matched copies try successive challenges 0, 0, 0, 1, 1.",
                "observer": "Observers 0 and 1",
                "clock": "At the fifth challenge observer 1 reads its own interval between two marked admissions.",
                "reading": "Only the last challenge separates this pair. On the entire two-source grammar every pair separates within five suitably chosen challenges.",
                "values": values(
                    [
                        ("Preparations distinguished", design["visible"]),
                        ("Classes after four challenges", design["counts"][3]),
                        ("Last receipt count, first preparation", latest[0]),
                        ("Last receipt count, other preparation", latest[1]),
                    ]
                ),
            },
            {
                "label": "Apply the two returns separately",
                "substrate": "Give six grants at one donor, six at the other, or six at each before the same probe.",
                "observer": "Observer 0",
                "clock": "Count receipts after observer 0 grants one probe and before it admits its own closing grant.",
                "reading": "The joint program has the same compact future as the blank. Each source alone changes the reading.",
                "values": values(
                    list(
                        zip(
                            ("Six at 0", "Six at 1", "Six at each", "Blank"),
                            common,
                            strict=True,
                        )
                    )
                ),
            },
            {
                "label": "Compare two calibrated outlet meters",
                "substrate": "Repeat each source program 162 times and close the ready doors.",
                "observer": "Outlet observers 32 through 37 and observer 0",
                "clock": "The outlets count their own collector-directed issues during preparation. The later probe ends at the next admission at 0.",
                "reading": "Both meters read one for the standard. On the repeated grant at 1 they read one and one half. Two such grants pass the held forecast.",
                "values": values(
                    [
                        (
                            "Unit at 0, pooled / signed",
                            " / ".join(map(str, calibrated["cycle0"])),
                        ),
                        (
                            "Unit at 1, pooled / signed",
                            " / ".join(map(str, calibrated["cycle1"])),
                        ),
                        (
                            "Two units at 1, pooled / signed",
                            " / ".join(map(str, calibrated["twoStandards1"])),
                        ),
                        (
                            "Mixed program, pooled / signed",
                            " / ".join(map(str, calibrated["mixedCycle"])),
                        ),
                    ]
                ),
            },
            {
                "label": "Compare grants across all working sites",
                "substrate": "On the same cleared sphere, replace a full turn of grants by payments at its neighbours. At boundary sites balance the two programs at a second outlet.",
                "observer": "All 38 working observers",
                "clock": "Each observer opens a fresh window when its preparation clears. It records the local payment directions during one further grant at the tested site.",
                "reading": "Each matched pair gives the same pooled collection and the same challenge at every station. Moving a single grant changes the challenge in every control. Individual outlet counts can still tell five matched pairs apart.",
                "values": values(
                    [
                        ("Matched challenges", all_sites["matchedHeldWindows"]),
                        (
                            "Changed challenges in controls",
                            all_sites["alteredControlChangesHeldProbe"],
                        ),
                        ("Independent source comparisons", all_sites["rank"]),
                        (
                            f"Payments after grant at {witness['station']}, two arms / control",
                            " / ".join(map(str, witness["probePayments"])),
                        ),
                    ]
                ),
            },
            work_null,
            target,
            door_cycle,
            balance_frame,
            calibration["card"](calibration["audit"]()),
            returns["card"](returns["audit"]()),
            turns["replay_frame"](),
            working["card"](working["audit"]()),
            portable["card"](portable["audit"]()),
            ternary["replay_frame"](),
            phase["replay_frame"](),
            pickup["replay_frame"](),
            release["replay_frame"](),
            *signed_exits["replay_frames"](),
            arrival["replay_frame"](),
        ],
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    result = json.dumps(main(), indent=2) + "\n"
    dest = HERE / "replay.json"
    if sys.argv[1:] == ["--record"]:
        dest.write_text(result)
    assert result == dest.read_text()
