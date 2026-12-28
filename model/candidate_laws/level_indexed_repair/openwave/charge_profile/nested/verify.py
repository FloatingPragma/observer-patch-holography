"""Read the two paid meters from local words, then open the exposure controls."""

import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
CALIBRATION = HERE.parents[2] / "experiments/local_service/screening/neutral_field/probe/verify.py"
inventory = runpy.run_path(str(CALIBRATION))["inventory"]


def signed(value):
    return (value + 1) % 3 - 1


def tickets(raw, doors, priority):
    """Check the two observers' words and return their addressed counts."""
    issued = Counter()
    received = Counter()
    outgoing = {}
    for station, word in raw.items():
        u = int(station)
        sides = []
        for b in bytes.fromhex(word):
            op, message = b % 8, b // 8
            if op < 3:
                v = doors[u][op]
                sides.append(op)
                issued[u, v, message] += 1
            else:
                assert op < 6 and priority[u][op - 3] >= 0
                received[priority[u][op - 3], u, message] += 1
        if sides:
            assert all(b == (a + 1) % 3 for a, b in zip(sides, sides[1:]))
            outgoing[u] = sides
    assert received == {edge: n for edge, n in issued.items() if edge[1] < len(doors)}
    return issued, outgoing


def meters(block, doors, priority, c, q, offset):
    # Only these funded future probe windows and the registered calibration enter.
    assert len(block["assays"]) == len(doors)
    values = []
    holdings = []
    for u, word in enumerate(block["assays"]):
        _, outgoing = tickets(word, doors, priority)
        assert set(outgoing) == {u} and len(outgoing[u]) in (1, 2)
        holding = len(outgoing[u]) - 1
        holdings.append(holding)
        values.append(q[u] * holding + offset[u][outgoing[u][0]])
    catchers = []
    assert set(block["probes"]) == set(map(str, doors[c]))
    for s in doors[c]:
        contacts, _ = tickets(block["probes"][str(s)], doors, priority)
        inward = doors[s].index(c)
        w = doors[s][(inward + 2) % 3]
        o = doors[s][(inward + 1) % 3]
        assert contacts[w, s, 0] == 1 and sum(contacts.values()) == 2
        catchers.append(o if contacts[s, o, 0] == 1 else c)
        assert contacts[s, catchers[-1], 0] == 1
    return values, holdings, catchers


def read(data):
    doors, priority = data["doors"], data["priority"]
    _, q, offset = inventory(doors)
    assert [signed(q[u]) for u in (8, 0, 16, 23)] == [1, -1, 0, 0]
    records = {}
    for key, configs in data["centres"].items():
        c = int(key)
        shell = doors[c]
        outside = sorted(set(range(38)) - {c, *shell})
        outlets = [doors[s][(doors[s].index(c) + 1) % 3] for s in shell]
        assert all(q[s] == 0 for s in shell)
        table = {}
        for mounting, runs in configs.items():
            preturn = int(mounting) if mounting != "None" else None
            before, stock0, calibrator = meters(runs["before"], doors, priority, c, q, offset)
            assert calibrator == [o if s == preturn else c for s, o in zip(shell, outlets)]
            assert set(u for u, value in enumerate(stock0) if value) == set(shell)
            for label, run in runs["exposures"].items():
                after, stock1, probe = meters(run["post"], doors, priority, c, q, offset)
                unit = signed(q[c])
                actual = [signed(b - a) for a, b in zip(before, after)]
                via = int(label[4:]) if label.startswith("via-") else None
                assert actual[c] == (0 if label == "spectator" else unit)
                assert [actual[s] for s in shell] == [
                    -unit if s == via else 0 for s in shell
                ]
                assert all(actual[s] == 0 for s in outside)
                assert stock1[c] == int(label != "spectator")
                assert probe == [
                    o if s in (via, preturn) else c for s, o in zip(shell, outlets)
                ]
                # After blind scoring, confirm one real paid exposure, or a quiet control.
                issues, _ = tickets(run["exposure"], doors, priority)
                assert issues == ({} if via is None else {(via, c, 0): 1})
                name = label if preturn is None else f"preturned-{preturn}/direct"
                table[name] = {
                    "coreDelta": actual[c], "shellDeltas": [actual[s] for s in shell],
                    "enclosedDelta": signed(actual[c] + sum(actual[s] for s in shell)),
                    "exteriorDelta": signed(sum(actual[u] for u in outside)),
                    "exposureCreditAtCore": int(via is not None),
                    "postProbeCatchers": probe, "openingProbeCatchers": calibrator,
                }
        # Different exposures, identical paid future windows at all 38 stations.
        for s in shell:
            actual = configs["None"]["exposures"][f"via-{s}"]["post"]
            sham = configs[str(s)]["exposures"]["direct"]["post"]
            assert actual == sham
        records[key] = {"shell": shell, "outsideCatchers": outlets, "exposures": table}
    return records


def replay(rows):
    frames = []
    for label, title, preparation, finding in (
        ("direct", "Charge the empty centre directly", "Grant one unit to 8.",
         "The centre gains one measured unit and the shell keeps its opening reading."),
        ("via-5", "Let observer 5 pay observer 8", "Grant the same unit to 5 and allow free repair.",
         "The core and shell changes cancel. The probe through 5 reaches exterior observer 0."),
        ("via-25", "Move the payment to observer 25", "Return to the same opening and fund 25.",
         "The compensating change moves to 25. The probe through 25 reaches observer 26."),
        ("preturned-5/direct", "Ask what the future probe can distinguish",
         "Start with 5 already turned one door ahead. Grant one unit directly to 8.",
         "Every post-exposure assay and probe word matches the 5-to-8 exposure. The opening probe and the exposure receipt distinguish their histories."),
    ):
        row = rows["8"]["exposures"][label]
        values = [
            ("Change at observer 8", row["coreDelta"]),
            ("Changes at 5, 25 and 7", row["shellDeltas"]),
            ("Enclosed ternary change", row["enclosedDelta"]),
            ("Opening probe catchers", row["openingProbeCatchers"]),
            ("Final probe catchers", row["postProbeCatchers"]),
        ]
        frames.append({
            "label": title, "substrate": preparation,
            "observer": "Observer 8, neighbours 5, 25 and 7, and the exterior catchers",
            "clock": f"8's exposure credits: 0 to {row['exposureCreditAtCore']}. Each independent probe pays its neighbour once before the catcher receives one credit.",
            "reading": finding,
            "values": [{"label": name, "value": str(value)} for name, value in values],
        })
    continued = json.loads((HERE / "continuations.json").read_text())
    mark = continued["ordinary"]["3-to-0"]["freshAtObserver11"]
    assert mark["localCredits"] == [1, 1] and mark["deliveredObserver0Marks"] == [1, 0]
    assert mark["localCredits"] == continued["reversed"]["3-to-0"]["freshAtObserver11"]["localCredits"]
    assert mark["deliveredObserver0Marks"] == continued["reversed"]["3-to-0"]["freshAtObserver11"]["deliveredObserver0Marks"]
    frames.append({
        "label": "Let observer 11 read a newly delivered clock mark",
        "substrate": "Move the centre to observer 0. Compare an issue from 3 with a direct grant at 0 and a preturned door at 3. On each cut, fund one new payment from 0 to 11.",
        "observer": "Observer 11, with its earlier book sealed",
        "clock": "Observer 11 receives its first credit on each exposure.",
        "reading": "The same new payment brings a different clock mark from observer 0. Reading the mark distinguishes the two preparations at once.",
        "values": [
            {"label": "Local credits at 11, indirect and direct", "value": str(mark["localCredits"])},
            {"label": "Marks delivered from 0", "value": str(mark["deliveredObserver0Marks"])},
            {"label": "Fresh compact word at 11 on both cuts (hex)", "value": mark["equalCompactWords"]["11"]},
        ],
    })
    return {
        "id": "nested-charge", "title": "Where does the compensating signed reading go?",
        "rows": ["OW-14", "OW-20"],
        "preparation": "Complete Level 0, seed 1879. Measure the holdings and first paid doors of 38 observers before and after a one-unit exposure.",
        "scope": "A ternary inventory and an addressed probe on the same cuts. The sign of an electric response and a neutron identification remain open.",
        "frames": frames,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    books = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    rows = read(books["ordinary"])
    assert rows == read(books["reversed"])
    path = HERE / "readings.json"
    content = json.dumps(rows, indent=2) + "\n"
    cards = json.dumps(replay(rows), indent=2, ensure_ascii=False) + "\n"
    if args.record:
        path.write_text(content)
        (HERE / "replay.json").write_text(cards)
    assert path.read_text() == content
    assert (HERE / "replay.json").read_text() == cards
    print("48 one-unit exposures; 2,736 funded local assays; 216 external probe windows.")
    print("18 matched shams reproduced every post-exposure probe and assay word.")
