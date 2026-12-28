"""Reconstruct the minimum capture chain cover and source ancestry from paid books."""

import argparse
from collections import defaultdict
import gzip
from itertools import combinations, product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parents[2] / "experiments/particle_identification/outlets/three_captures"
sys.path.insert(0, str(ARCHIVE.parents[1]))
from outlets.three_captures.read import append_books, causal_order, read, verify_case  # noqa: E402 — load the repository-local implementation.


def chain_count(events, past):
    """Exhaust all assignments to k lines. Each line must be totally ordered."""
    for k in range(len(events) + 1):
        for assignment in product(range(k), repeat=len(events)):
            if all(
                assignment[i] != assignment[j]
                or events[i] in past[events[j]]
                or events[j] in past[events[i]]
                for i, j in combinations(range(len(events)), 2)
            ):
                return k
    raise RuntimeError("Singleton cover missing")


def observations(bank, case, marked=True):
    sites, roster = bank["sites"], bank["rosters"]
    science = append_books(*case["flight"])
    _, books = read(science, roster)
    _, past = causal_order(books)
    traps = sites["traps"]
    captures = {}
    for i, u in enumerate(traps):
        rows = books.get(u, [])
        if rows:
            (receipt,) = rows
            assert receipt[0] and receipt[2:4] == (1, 1)
            captures[i] = (u, receipt[2])
    # Confirm the measured traps by their independently paid downstream witnesses.
    tasks, witnesses = read(case["query"], roster, science)
    assert tasks == {(u, sites["tasks"][i]): 1 for i, (u, _) in captures.items()}
    for i in captures:
        assert witnesses[sites["tasks"][i]][0][2:4] == (1, 1)
    relays = []
    for source, relay in zip(sites["inputs"], sites["relays"]):
        matches = [
            (relay, entry) for incoming, sender, entry, _, _ in books.get(relay, [])
            if incoming and sender == source
        ]
        assert len(matches) <= 1
        relays.append(matches[0] if matches else None)
    ancestry = [
        "".join("1" if event is not None and i in captures and event in past[captures[i]]
                else "0" for i in range(3)) for event in relays
    ]
    checked = verify_case(sites, roster, case, marked)
    origin = [sites["relays"][0], 1]
    originals = sum(case["flightPages"].get(str(u)) == origin for u, _ in captures.values())
    hub = checked["hub"]
    # Three sends at one hub are a positive order control in the same exposure.
    issues = [(sites["hub"], entry) for incoming, _, entry, _, _ in hub if not incoming]
    if issues:
        assert chain_count(issues[:3], past) == 1
    return {
        "captures": list(captures), "width": chain_count(list(captures.values()), past),
        "sourceReachability": ancestry, "parentOriginalAtTraps": originals,
        "hubFirstIssueCredit": next((r[3] for r in hub if not r[0]), None),
    }


def signature(raw):
    # The lab may have admitted inputs in several groups. Observers do not receive
    # an empty stage boundary or a simultaneous-clock annotation.
    return json.dumps([append_books(*raw["flight"]), raw["flightPages"], raw["query"],
                       raw["witnessPages"], raw["panel"], raw["confirmation"]], sort_keys=True)


def partition(groups):
    return sorted(sorted(v) for v in groups.values())


def archive(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def analyze():
    original = archive(ARCHIVE / "books.json.gz")
    held = archive(ARCHIVE / "hidden/books.json.gz")
    assert set(original) == set(held) == {
        f"{h}/{r}/{p}" for h in (1841, 330) for r in range(3) for p in range(2)
    }
    reference = None
    for mounting in original:
        bank = original[mounting]
        controls = {}
        for name in ("0", "1", "6", "7", "parentFirst", "helpersFirst"):
            for mark in (0, 1):
                row = observations(bank, bank["trials"][f"{mark}/{name}"], bool(mark))
                assert row["width"] == len(row["captures"])
                if mark:
                    controls[name] = row
                else:
                    assert row["parentOriginalAtTraps"] == 0
                    unmarked = row
            for field in ("width", "sourceReachability", "captures", "hubFirstIssueCredit"):
                assert unmarked[field] == controls[name][field]
        assert [controls[x]["width"] for x in ("0", "1", "6", "7", "parentFirst", "helpersFirst")] == [0, 1, 2, 3, 3, 3]
        assert [controls[x]["parentOriginalAtTraps"] for x in ("1", "6", "7", "parentFirst", "helpersFirst")] == [1, 0, 3, 3, 0]
        assert controls["7"]["sourceReachability"] == ["111"] * 3
        assert controls["parentFirst"]["sourceReachability"] == ["111", "011", "011"]
        assert controls["7"]["hubFirstIssueCredit"] == 3 and controls["parentFirst"]["hubFirstIssueCredit"] == 1

        # Resolve the ten additional schedules only after selecting the reader.
        external = held[mounting]
        group_reach, group_full = defaultdict(list), defaultdict(list)
        schedules = {}
        for name, case in sorted(external["trials"].items()):
            if len(name.replace("/", "")) != 3:
                continue
            row = observations(external, case)
            assert row["width"] == 3
            key = "/".join(row["sourceReachability"])
            schedules[name] = key
            group_reach[key].append(name)
            group_full[signature(case)].append(name)
        assert len(schedules) == 13
        assert ["012", "0/12", "12/0"] == [
            next(n for n, code in schedules.items() if code == "/".join(controls[old]["sourceReachability"]))
            for old in ("7", "parentFirst", "helpersFirst")
        ]
        groups = partition(group_reach)
        assert groups == partition(group_full) and len(groups) == 9
        assert [g for g in groups if len(g) > 1] == [
            ["1/0/2", "1/02", "1/2/0"], ["2/0/1", "2/01", "2/1/0"]
        ]
        result = {"controls": controls, "allSchedules": schedules, "equivalenceClasses": groups}
        if reference is None:
            reference = result
        assert result == reference
    return {"mountings": len(original), "threeSourceSchedules": 13, "heldAdditionalSchedules": 10,
            "example": original["1841/0/0"]["sites"], **reference}


def replay(summary):
    controls = summary["controls"]
    joint, first = controls["7"], controls["parentFirst"]
    frames = []

    def add(label, preparation, observer, clock, finding, pairs):
        frames.append({
            "label": label, "substrate": preparation, "observer": observer,
            "clock": clock, "reading": finding,
            "values": [{"label": key, "value": str(value)} for key, value in pairs],
        })

    add("Count the chains needed to reach the traps",
        "Fund all three inputs on the prepared Level 202 collar. Let ordinary repair clear before paying for three separate work tests.",
        "Traps 369, 1843 and 1895 and their witnesses 272, 332 and 1890",
        "Each trap and each successful work witness records one receipt on its own first credit.",
        "The three captures are pairwise unordered on the paid records. One original from 328 can still be copied to all three.",
        [("Minimum lines through joint catches", joint["width"]),
         ("Catches with the original", joint["parentOriginalAtTraps"]),
         ("Lines with the parent alone", controls["1"]["width"]),
         ("Lines with only the auxiliaries", controls["6"]["width"])])
    add("Trace who can precede capture at 369",
        "Compare all inputs funded together with the parent admitted alone through clearance before the auxiliaries.",
        "Traps and the three relays 328, 1846 and 1888",
        "On the two histories hub 1841 makes its first payment on different credits. Every trap still catches at its own first credit.",
        "In the joint run every relay input lies in the past of every trap. When the parent clears first, neither auxiliary input can reach the parent-arm capture.",
        [("Relay-to-369 ancestry, joint", [int(r[0]) for r in joint["sourceReachability"]]),
         ("Relay-to-369 ancestry, parent first", [int(r[0]) for r in first["sourceReachability"]]),
         ("Credits at 1841's first issue", [joint["hubFirstIssueCredit"], first["hubFirstIssueCredit"]]),
         ("Lines through the three traps", [joint["width"], first["width"]])])
    hidden = [branch for branch in summary["equivalenceClasses"] if len(branch) > 1]
    add("Hold the other release schedules out",
        "After auxiliary 1 clears, admit the parent and auxiliary 2 together or in either order. Repeat with auxiliary 2 first. Compare every held flight and detector book.",
        "All paid flight and work stations, including two visible traps and their work witnesses",
        "Each book retains its own entry order; concatenation adds no stage-boundary message.",
        "These two triplets of schedules yield identical pooled readings within each triplet. The nine ancestry answers distinguish every difference that the archived panel can see.",
        [("Three-input schedules per mounting", summary["threeSourceSchedules"]),
         ("Distinguishable classes", len(summary["equivalenceClasses"])),
         ("Indistinguishable groups, input 0 is the parent", hidden),
         ("Mountings", summary["mountings"])])
    return {"id": "three-catch-histories", "rows": ["OW-24"],
            "title": "How many lines reach three captures?",
            "preparation": "Replay paid captures on a prepared Level 202 collar, first with selected sources removed, then in thirteen orders.",
            "scope": "Causal width, shared originals and source ancestry are measured on paid records. A muon tag, electron, neutral ejecta and a closed energy ledger remain open.",
            "frames": frames}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    summary = analyze()
    result = json.dumps(summary, indent=2, sort_keys=True) + "\n"
    cards = json.dumps(replay(summary), indent=2, ensure_ascii=False) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(result)
        (HERE / "replay.json").write_text(cards)
    assert path.read_text() == result
    assert (HERE / "replay.json").read_text() == cards
    print("12 mountings; minimum covers 0, 1, 2 or 3. All 156 three-source histories need 3.")
    print("Nine reachability classes reproduce precisely the nine pooled book classes.")
