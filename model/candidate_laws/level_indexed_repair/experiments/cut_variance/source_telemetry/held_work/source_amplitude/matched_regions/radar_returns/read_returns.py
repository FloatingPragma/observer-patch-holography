"""Find which two-way comparisons the dated tickets could carry in one union sweep."""

import argparse
from collections import Counter, defaultdict, deque
from itertools import combinations, permutations
import json
from math import comb
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
SURVEY = HERE.parents[1] / "boundary_survey"
sys.path.insert(0, str(SURVEY))
from read_survey import CUT, REGIONS, after_source, analyze, book, load


def possible_echoes(records, sent, received):
    # Edges follow local journal order and the two entries of each transfer.
    by_home = defaultdict(list)
    for i, row in enumerate(records):
        by_home[row[0]].append(i)
    successors = [set() for _ in records]
    for entries in by_home.values():
        entries.sort(key=lambda i: records[i][1])
        for left, right in zip(entries, entries[1:]):
            assert records[right][1] == records[left][1] + 1
            successors[left].add(right)
    for ticket, i in received.items():
        successors[sent[ticket]].add(i)

    degree = [0] * len(records)
    for neighbours in successors:
        for j in neighbours:
            degree[j] += 1
    ready = deque(i for i, n in enumerate(degree) if n == 0)
    order = []
    while ready:
        i = ready.popleft()
        order.append(i)
        for j in successors[i]:
            degree[j] -= 1
            if degree[j] == 0:
                ready.append(j)
    assert len(order) == len(records)
    future = [0] * len(records)
    for i in reversed(order):
        for j in successors[i]:
            future[i] |= 1 << j | future[j]

    # An arbitrary local mark can persist. The first caller issue gives the
    # largest outgoing cone, and its last receipt the largest incoming cone.
    # At the respondent both an actual receipt and a later issue are required.
    endpoints = {}
    replies = {}
    for h, entries in by_home.items():
        issues = [i for i in entries if records[i][3] < 3]
        hits = [i for i in entries if records[i][3] >= 3]
        if issues and hits:
            endpoints[h] = (issues[0], hits[-1])
        replies[h] = [
            (j, k) for j in hits for k in issues if records[j][1] < records[k][1]
        ]
    echoes = set()
    for a, (depart, finish) in endpoints.items():
        for b, candidates in replies.items():
            if a != b and any(
                (future[depart] >> j) & 1 and (future[k] >> finish) & 1
                for j, k in candidates
            ):
                echoes.add((a, b))
    return echoes


def calibration():
    def dated_transfers(pairs):
        # Each home has an independently offset credit counter, and records
        # are deliberately stored in a different order from their causality.
        records, sent, hit = [], {}, {}
        entries = Counter()
        credit = Counter({h: 100 * h for h in range(3)})
        for n, (a, b) in enumerate(pairs):
            for h, code, table in ((a, 0, sent), (b, 3, hit)):
                entries[h] += 1
                credit[h] += int(code == 3)
                table[n] = len(records)
                records.append((h, entries[h], credit[h], code, n, 0))

        def reverse(index):
            return {n: len(records) - 1 - i for n, i in index.items()}

        return possible_echoes(list(reversed(records)), reverse(sent), reverse(hit))

    pairs = list(permutations(range(3), 2))
    assert dated_transfers(
        [edge for a, b in pairs for edge in ((a, b), (b, a))]
    ) == set(pairs)
    assert not dated_transfers([(0, 2), (1, 2)])


def same_beam(paths, records, sent, received):
    _, _, first, last = paths[1, 4]
    beam = []
    ticket = first
    while True:
        send, hit = records[sent[ticket]], records[received[ticket]]
        beam.append((send, hit))
        if ticket == last:
            break
        ticket = records[received[ticket] + 1][4]
    sites = [beam[0][0][0]] + [r[0] for _, r in beam]
    assert sites == [1, 4, 15, 30, 15, 28, 15, 4, 1]
    # Report issues to returns on the same named clock.
    intervals = {}
    for h, i, j in ((1, 0, 7), (4, 1, 6), (15, 2, 3)):
        send, receive = beam[i][0], beam[j][1]
        assert send[0] == receive[0] == h and send[1] < receive[1]
        intervals[str(h)] = [list(send[4]), send[2], list(receive[4]), receive[2]]
    return {"sites": sites, "localIssueAndReceipt": intervals}


def read():
    calibration()
    archive = load(SURVEY / "books.json.gz")
    matched = {1500: (6, 15, 7, 14), 1501: (0, 9, 1, 8)}
    rows, total = {}, Counter()
    for seed in (1499, 1500, 1501):
        subdir = "nested_sources" if seed == 1501 else ""
        source = load(CUT / subdir / f"books-202-{seed}.json.gz")
        sites = {int(h): opening for h, opening in source["sites"].items()}
        direction_counts = Counter()
        one_per_side = []
        best = {}
        details = {}
        for m in range(16):
            state = after_source(
                sites, book(source["modes"]["location"]["runs"][str(m)]["words"])
            )
            paths, rs, sent, received = analyze(
                REGIONS["union"], state, archive[f"{seed}/{m}"]["union"]
            )
            echoes = possible_echoes(rs, sent, received)
            homes = sorted({r[0] for r in rs})
            assert len(homes) == 67
            count = 0
            for a, b, c in combinations(homes, 3):
                pairs = ((a, b), (a, c), (b, c))
                if all(edge in echoes or edge[::-1] in echoes for edge in pairs):
                    count += 1
                    assert not all(
                        edge in echoes and edge[::-1] in echoes for edge in pairs
                    )
            one_per_side.append(count)
            total["sweeps"] += 1
            total["testedTriples"] += comb(len(homes), 3)
            directions = [(15, 30), (30, 15)]
            door = tuple(e in echoes for e in directions)
            direction_counts[str(door)] += 1
            if m not in matched.get(seed, ()):
                continue
            for h in set(homes) - {15, 30}:
                unavailable = set(permutations((h, 15, 30), 2)) - echoes
                best.setdefault(h, set()).update(unavailable)
            fixed = set(permutations((4, 15, 30), 2)) - echoes
            details[str(m)] = {"missingFor4_15_30": sorted(fixed)}
            if seed == 1501:
                assert fixed == {(15, 4)}
                details[str(m)]["beam"] = same_beam(paths, rs, sent, received)
        row = {
            "canReturn15Via30_and30Via15": dict(direction_counts),
            "oneDirectionPerSideMinMax": [min(one_per_side), max(one_per_side)],
        }
        assert (
            row["oneDirectionPerSideMinMax"]
            == {1499: [46, 474], 1500: [52, 128], 1501: [99, 127]}[seed]
        )
        if best:
            least = min(len(d) for d in best.values())
            row["fewestMissingWith15And30AcrossMatchedArms"] = {
                str(h): sorted(d) for h, d in sorted(best.items()) if len(d) == least
            }
            row["matchedArms"] = details
        rows[str(seed)] = row
    assert total["sweeps"] == 48
    return {
        "sweeps": total["sweeps"],
        "testedTriples": total["testedTriples"],
        "sixReturnTriples": 0,
        "openings": rows,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    data = json.dumps(read(), indent=2) + "\n"
    target = HERE / "returns.json"
    if args.record:
        target.write_text(data)
    assert data == target.read_text()
    print(
        "Verified 48 union sweeps, the three-clock controls and the matched 1501 beam."
    )
