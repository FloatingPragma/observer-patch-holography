"""Compare two local books and the records at three nested boundaries."""

from argparse import ArgumentParser
from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = HERE.parents[1]


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def compare(books, sites, boundaries, cuts, kit):
    annulus = sorted(boundaries[cuts[2]][0] - boundaries[cuts[0]][0])
    changed = [h for h in annulus if books[0].get(h, b"") != books[1].get(h, b"")]
    gross = [h for h in changed if Counter(books[0].get(h, b"")) != Counter(books[1].get(h, b""))]
    cut_results = []
    for cut in cuts:
        _, edges = boundaries[cut]
        cohorts = [sorted(set(homes)) for homes in zip(*edges)]
        reports = [
            [h for h in homes if books[0].get(h, b"") != books[1].get(h, b"")]
            for homes in cohorts
        ]
        witnesses = []
        for u, v in edges:
            orders = []
            for book in books:
                paired = []
                for h, peer in ((u, v), (v, u)):
                    doors = sites[h]["near"] + sites[h]["priority"]
                    paired.append(kit["entries"](book.get(h, b""), peer, doors))
                (sent, received, order), (back, into, other_order) = paired
                assert sent == into and received == back
                assert order == bytes(w ^ 1 for w in other_order)
                orders.append(order)
            if orders[0] != orders[1]:
                witnesses.append([u, v])
        cut_results.append(dict(cut=cut, reportingCounts=list(map(len, cohorts)),
                                changedBySide=reports, sharedBit=all(reports),
                                changedBilateralDoors=witnesses))
    return dict(cuts=cut_results, annularSites=len(annulus), changedBooks=changed,
                changedWordHistograms=gross)


def witness(book, sites, origins, kit):
    result = {}
    for home, peer in ((56, 37), (37, 56)):
        credit, page = origins[str(home)]
        site = {**sites[home], "credit": credit, "debit": page - credit}
        notes = kit["station_log"](book, {home: site}, home, {peer})
        result[str(home)] = [[row["entry"], row["credit"], row["direction"], row["label"]]
                             for row in notes]
    return result


def decode(arm):
    return {int(h): bytes.fromhex(tape) for h, tape in arm.items()}


def check():
    kit = run_path(str(HERE.parent / "read.py"))
    arch = load(LAB / "books-202-1500.json.gz")
    sites = {int(h): site for h, site in arch["sites"].items()}
    boundaries = list(kit["rims"](sites, arch["sink"]))
    assert {0, 3} <= boundaries[3][0]
    table = {}
    for seed, record in load(HERE / "books.json.gz").items():
        for mask in range(8):
            arms = [decode(record["arms"][f"{mask}/{h}"]) for h in (0, 3)]
            row = compare(arms, sites, boundaries, (3, 4, 5), kit)
            for donor, book in zip((0, 3), arms, strict=True):
                # All working stocks return to their opening value upon clearance.
                counts = {h: sum(1 if (w & 7) < 3 else -1 for w in words)
                          for h, words in book.items()}
                extra = [h for i, h in enumerate((9, 4, 6)) if mask & (1 << i)]
                assert {h: n for h, n in counts.items() if n} == dict.fromkeys([donor, *extra], 1)
            row["witness"] = [witness(b, sites, record["witnessOrigins"], kit) for b in arms]
            table[f"{seed}/{mask}"] = row
    selected = table["1500/7"]
    assert [c["sharedBit"] for c in selected["cuts"]] == [False, True, False]
    assert selected["cuts"][1]["changedBilateralDoors"] == [[56, 37]]
    assert selected["changedBooks"] == [2, 37, 56] and not selected["changedWordHistograms"]
    second = load(HERE.parent / "books-202-1501.json.gz")
    sites2 = {int(h): site for h, site in second["sites"].items()}
    cuts2 = list(kit["rims"](sites2, second["sink"]))
    assert {2, 9} <= cuts2[5][0]
    pair = [decode(second["modes"]["location"]["runs"][str(i)]["words"]) for i in (13, 15)]
    other = compare(pair, sites2, cuts2, (5, 6, 7), kit)
    assert [c["sharedBit"] for c in other["cuts"]] == [False, True, False]
    assert not other["cuts"][1]["changedBilateralDoors"] and not other["changedWordHistograms"]
    return dict(backgroundComparisons=table, archivedSecondOpening=other)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    output = json.dumps(check(), indent=2, sort_keys=True) + "\n"
    dest = HERE / "readings.json"
    if args.record:
        dest.write_text(output)
    assert dest.read_text() == output
    print("Verified sixteen source pairs and the separate archived comparison on three cuts.")
