"""Check source-exchange nulls, the only paid boundary and a funded side witness."""

import gzip
from itertools import combinations, product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
GUIDE = HERE.parents[1]
sys.path.insert(0, str(HERE.parent))
from in_flight.funding import assignments
from relay import tape_graph


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def exposure(subset, varied, choice, fixed, schedule):
    code = f"{choice}{fixed}" if subset[0] == varied else f"{fixed}{choice}"
    mode = "joint"
    if schedule == "serial":
        mode = "ij" if subset[0] == varied else "ji"
    return f"{subset[0]},{subset[1]}/{code}/{mode}"


def split(pages, chamber):
    inside = {u: raw for u, raw in pages.items() if int(u) in chamber}
    return inside, {u: raw for u, raw in pages.items() if int(u) not in chamber}


def check():
    groups = load(GUIDE / "books.json.gz")
    chart = json.loads((GUIDE / "aperture.json").read_text())
    marked = load(HERE.parent / "in_flight/donor_readout/books.json.gz")
    active = load(HERE.parent / "in_flight/books.json.gz")
    totals = {
        "quartets": 0,
        "marked_nonzero": 0,
        "two_probe_changed": 0,
        "two_probe_pairs": 0,
    }
    for name, guide in groups.items():
        for pair in combinations((0, 2, 4), 2):
            for varied, fixed in product(pair, (0, 1)):
                other = next(v for v in pair if v != varied)
                ports = guide["ports"]
                branch = ports[str(varied)]
                chamber = set(branch["donors"]) | {branch["join"]}
                companion = ports[str(other)]["donors"][fixed]
                chamber_books = {"joint": {}, "serial": {}}
                outside = {}
                work = {}
                positive = []
                standard = marked["short"]["coded"][f"solo/{varied}/0"]["1841"]
                first_mask = bytes.fromhex(standard)[0] // 8
                for schedule in ("joint", "serial"):
                    coded = []
                    for choice in (0, 1):
                        case = exposure(pair, varied, choice, fixed, schedule)
                        row = guide["cases"][case]
                        donor = branch["donors"][choice]
                        funding = [set(batch) for batch in row["funding"]]
                        assert funding == (
                            [{donor}, {companion}]
                            if schedule == "serial"
                            else [{donor, companion}]
                        )
                        for site in (donor, companion):
                            assert bytes.fromhex(row["pages"][str(site)])[0] < 3
                        inside, rest = split(row["pages"], chamber)
                        assert len(inside) == 2 and set(map(int, inside)) == {
                            donor,
                            branch["join"],
                        }
                        chamber_books[schedule][choice] = inside
                        outside[schedule, choice] = rest
                        work[schedule, choice] = row["work"]
                        graph = tape_graph(row["pages"], chart)
                        _, issues, receipts, credits = graph
                        edge = (branch["join"], branch["gate"], 1)
                        assert {
                            t for t in issues if (t[0] in chamber) != (t[1] in chamber)
                        } == {edge}
                        send, sent_mark = issues[edge]
                        receive, mark = receipts[edge]
                        assert (send, receive, sent_mark, mark) == (
                            (edge[0], 2),
                            (edge[1], 1),
                            0,
                            0,
                        )
                        assert credits[send] == credits[receive] == 1
                        (ordered,) = assignments(graph, {donor: 0, companion: 0})
                        words = bytes.fromhex(row["pages"]["1841"])
                        assert set(ordered) == {donor, companion} and len(words) == 2
                        solo = (
                            (varied, other) if schedule == "serial" else (other, varied)
                        )
                        for source, inlet in zip((donor, companion), solo):
                            entry = ordered.index(source)
                            payer = chart["1841"][1][words[entry] - 3]
                            assert payer == guide["leads"][str(inlet)][-2]
                        labelled = marked[name]["coded"][case]
                        coded.append(
                            bytes.fromhex(labelled["1841"])[0] // 8 == first_mask
                        )
                    assert outside[schedule, 0] == outside[schedule, 1]
                    assert work[schedule, 0] == work[schedule, 1]
                    positive.append(coded[0] - coded[1])
                    if pair == (0, 2):
                        trials = active["cases"][name + "/silent"]
                        readouts = []
                        for choice in (0, 1):
                            case = exposure(pair, varied, choice, fixed, schedule)
                            pages = trials[case]["both"]["pages"]
                            readouts.append(split(pages, chamber)[1])
                            tape_graph(pages, active["aperture"])
                        totals["two_probe_pairs"] += 1
                        totals["two_probe_changed"] += readouts[0] != readouts[1]
                assert chamber_books["joint"] == chamber_books["serial"]
                assert positive == [0, 1]
                totals["marked_nonzero"] += 1
                totals["quartets"] += 1
    # The independently funded instrument can give two distinct positive
    # readings in the catcher's own book. Enumerate the suppliers again.
    orders = {}
    for name, fixed, mode in product(("short", "long"), ("0", "1"), ("joint", "ji")):
        group = active["cases"][name + "/silent"]
        payers = []
        for variant in ("0", "1"):
            case = f"0,2/{fixed}{variant}/{mode}"
            shot = group[case]["both"]
            graph = tape_graph(shot["pages"], active["aperture"])
            _, _, received, credits = graph
            at_1841 = sorted(
                (credits[end], ticket[0])
                for ticket, (end, _) in received.items()
                if ticket[1] == 1841
            )
            assert [n for n, _ in at_1841] == [1, 2]
            payers.append(at_1841[1][1])
            deposits = {int(u): n for u, n in shot["sources"].items()} | {
                int(u): data["cut"][u] for u, data in shot["grants"].items()
            }
            sources = assignments(graph, deposits)
            if (name, mode, variant) == ("long", "ji", "1"):
                assert sources == [(1896, 1913), (1913, 1896)]
            assert len(sources) > 1
        expected = {
            ("short", "ji"): [1846, 1846],
            ("short", "joint"): [1846, 1846],
            ("long", "ji"): [328, 1888],
            ("long", "joint"): [328, 328],
        }
        assert payers == expected[name, mode]
        orders[f"{name}/{fixed}/{mode}"] = payers
    assert totals == {
        "quartets": 24,
        "marked_nonzero": 24,
        "two_probe_changed": 16,
        "two_probe_pairs": 16,
    }
    return totals | {"secondPayersWithProbes": orders}


if __name__ == "__main__":
    print(json.dumps(check(), sort_keys=True))
