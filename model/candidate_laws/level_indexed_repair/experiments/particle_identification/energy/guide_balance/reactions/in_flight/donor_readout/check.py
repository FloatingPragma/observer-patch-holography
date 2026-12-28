"""Read donor identities at the receiver and compare exact compatible funding histories."""

from collections import Counter, defaultdict
from graphlib import TopologicalSorter
from itertools import combinations, product
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
GUIDE = HERE.parents[2]
sys.path.insert(0, str(HERE.parents[1]))
from in_flight.funding import assignments
from relay import strip, tape_graph


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def observations(pages, chart):
    seen = []
    for word in bytes.fromhex(pages.get("1841", "")):
        door = word % 8
        assert 3 <= door < 6
        seen.append((chart["1841"][1][door - 3], word // 8))
    return seen


def calibrate(guide, solo, chart):
    calibration = defaultdict(dict)
    for case, row in guide["cases"].items():
        if case.startswith("solo/"):
            ((donor,),) = row["funding"]
            ((side, mark),) = observations(solo[case], chart)
            calibration[side][donor] = mark
    assert len(calibration) == 3 and all(
        len(group) == 2 for group in calibration.values()
    )
    return calibration


def decode(heard, calibration):
    if len(heard) != 2:
        return []
    (left, a), (right, b) = heard
    if left == right or left not in calibration or right not in calibration:
        return []
    possible = []
    for x, first in calibration[left].items():
        for y, second in calibration[right].items():
            if first | second != b:
                continue
            if a == b:
                possible.append(("joint", y, x))
            if a == first:
                possible.append(("serial", x, y))
    return sorted(possible)


def donor_support(graph, donors):
    """Propagate sets of initially marked donor sites along witnessed tickets."""
    parents, issues, receipts, _ = graph
    incoming = {e: ticket for ticket, (e, _) in receipts.items()}
    outgoing = {e: ticket for ticket, (e, _) in issues.items()}
    support = defaultdict(set, {u: {u} for u in donors})
    sent = {}
    receiver = []
    for event in TopologicalSorter(parents).static_order():
        u, _ = event
        if event in outgoing:
            sent[outgoing[event]] = support[u].copy()
        else:
            names = sent[incoming[event]]
            support[u] |= names
            if u == 1841:
                receiver.append(names)
    return receiver


def check_work(pages, suffixes, unmarked, chart, enrolled):
    # Include each endpoint and its own earlier local book in the check.
    tasks = 0
    for dose, extra in enumerate(suffixes):
        expected = unmarked["work"][dose]
        assert expected["deposit"] == dose
        assert {u: strip(raw) for u, raw in extra.items()} == {
            u: details["words"] for u, details in expected["pages"].items()
        }
        for u, details in expected["pages"].items():
            before = bytes.fromhex(pages.get(u, ""))
            assert sum(v % 8 >= 3 for v in before) == details["earlierCredit"]
            assert sum(v % 8 < 3 for v in before) == details["earlierDebit"]
        after = pages | {u: pages.get(u, "") + raw for u, raw in extra.items()}
        tape_graph(after, chart)
        issued = bytes.fromhex(extra.get("1841", ""))
        assert len(issued) == max(0, enrolled + dose - 1)
        if issued:
            merged = observations(pages, chart)[-1][1]
            assert all(v % 8 < 3 and v // 8 == merged for v in issued)
        tasks += len(issued)
    return tasks


def three_bit_limits():
    # Each donor of a given inlet must have a different solo signature. The
    # assignment order within an inlet is immaterial for injectivity.
    pairs = list(combinations(range(8), 2))

    def admissible(a, b, both_orders):
        unions = {x | y for x in a for y in b}
        return len(unions) == 4 and all(
            x | y != x and (not both_orders or x | y != y) for x in a for y in b
        )

    choices = list(product(pairs, repeat=3))
    assert len(choices) == 21952
    feasible = sum(
        admissible(a, b, True) and admissible(b, c, True) and admissible(a, c, False)
        for a, b, c in choices
    )
    assert feasible == 0
    return len(choices)


def run():
    archive = load(HERE / "books.json.gz")
    reference = load(GUIDE / "books.json.gz")
    old = load(HERE.parent / "books.json.gz")
    chart = json.loads((GUIDE / "aperture.json").read_text())
    calibration = calibrate(reference["short"], archive["short"]["coded"], chart)
    counts = Counter()
    examples = {}
    joined = calibrate(reference["short"], archive["short"]["joined"], chart)
    blank = calibrate(reference["short"], archive["short"]["blank"], chart)
    matched = defaultdict(set)
    alternatives = Counter()
    fibres = defaultdict(set)
    work_tickets = 0
    donors = {d for group in calibration.values() for d in group}
    probe_counts = Counter()
    for guide, group in archive.items():
        cases = reference[guide]["cases"]
        for case, unmarked in cases.items():
            deposits = {d: 0 for batch in unmarked["funding"] for d in batch}
            work_tickets += check_work(
                group["coded"][case],
                group["work"][case],
                unmarked,
                chart,
                len(deposits),
            )
            for setting in ("coded", "swapped", "joined", "blank"):
                pages = group[setting][case]
                assert {u: strip(raw) for u, raw in pages.items()} == unmarked["pages"]
                graph = tape_graph(pages, chart)
                if len(deposits) != 2:
                    assert len(observations(pages, chart)) == len(deposits)
                    continue
                # The initial donors' first journal entry is an issue. In the
                # serial preparation the second donor is still at version zero.
                assert all(bytes.fromhex(pages[str(u)])[0] % 8 < 3 for u in deposits)
                (actual,) = assignments(graph, deposits)
                kind = "joint" if len(unmarked["funding"]) == 1 else "serial"
                expected = (kind, *actual)
                heard = observations(pages, chart)
                if setting == "coded":
                    assert decode(heard, calibration) == [expected]
                    counts[kind] += 1
                    support = donor_support(graph, donors)
                    assert support == [
                        set(deposits) if kind == "joint" else {actual[0]},
                        set(deposits),
                    ]
                    if "/00/" in case and guide == "short":
                        examples[case] = {"receipts": heard, "result": expected}
                elif setting == "swapped":
                    (result,) = decode(heard, calibration)
                    assert result[0] == kind
                    assert (result == expected) == ("0," not in case.split("/")[0])
                    counts["swapped wrong"] += result != expected
                else:
                    possibilities = decode(
                        heard, joined if setting == "joined" else blank
                    )
                    assert expected in possibilities and len(possibilities) >= 4
                    alternatives[setting, len(possibilities)] += 1
                    fibres[guide, setting, tuple(heard)].add(expected)
            if len(deposits) == 2 and len(unmarked["funding"]) == 1:
                pair, donor_choice, _ = case.split("/")
                same = [
                    k
                    for k in ("ij", "ji")
                    if cases[f"{pair}/{donor_choice}/{k}"]["pages"]["1841"]
                    == unmarked["pages"]["1841"]
                ]
                assert len(same) == 1
                i, j = map(int, pair.split(","))
                matched[i, j].add(i if same == ["ij"] else j)
        for case, probe in group["probe"].items():
            chart_probe = old["aperture"]
            silent = old["cases"][guide + "/silent"][case]["both"]
            assert {u: strip(raw) for u, raw in probe["pages"].items()} == silent[
                "pages"
            ]
            assert {k: v for k, v in probe.items() if k != "pages"} == {
                k: v for k, v in silent.items() if k != "pages"
            }
            possible = assignments(
                tape_graph(probe["pages"], chart_probe),
                {int(u): n for u, n in probe["sources"].items()}
                | {int(u): v["cut"][u] for u, v in probe["grants"].items()},
            )
            heard = observations(probe["pages"], chart_probe)
            decoded = decode(heard, calibration)
            assert len(decoded) <= 1
            status = "rejected"
            if decoded:
                ((kind, x, y),) = decoded
                status = (
                    "funding compatible" if (x, y) in possible else "funding impossible"
                )
                if status == "funding impossible" and "disturbance" not in examples:
                    examples["disturbance"] = {
                        "guide": guide,
                        "case": case,
                        "receipts": heard,
                        "result": decoded[0],
                        "compatible": possible,
                    }
            probe_counts[status] += 1
            assert len(possible) > 1
    assert counts == Counter(joint=24, serial=48, **{"swapped wrong": 48})
    assert dict(matched) == {(0, 2): {0, 2}, (0, 4): {0}, (2, 4): {2, 4}}
    assert work_tickets == 228
    sizes = Counter(
        (setting, len(answers))
        for (_, setting, _), answers in fibres.items()
        for _ in answers
    )
    return {
        "workTickets": work_tickets,
        "indistinguishablePerShot": [
            {"placement": k, "answers": n, "shots": v}
            for (k, n), v in sorted(sizes.items())
        ],
        "shortSoloCalibration": dict(calibration),
        "pairedCorrect": counts["joint"] + counts["serial"],
        "jointCorrect": counts["joint"],
        "serialCorrect": counts["serial"],
        "swappedWrong": counts["swapped wrong"],
        "controls": [
            {"placement": s, "possibleAnswers": n, "shots": v}
            for (s, n), v in sorted(alternatives.items())
        ],
        "disturbance": dict(probe_counts),
        "threeBitMountingsExcluded": three_bit_limits(),
        "examples": examples,
    }


if __name__ == "__main__":
    result = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    target = HERE / "readings.json"
    if sys.argv[1:] == ["--record"]:
        target.write_text(result)
    assert target.read_text() == result
    print("Two-credit donor identifications, controls and three-bit bound verified.")
