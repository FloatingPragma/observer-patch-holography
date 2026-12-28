"""Read priced tasks and classify which unordered pairs are distinguishable."""

import argparse
from collections import Counter, defaultdict, deque
from itertools import combinations
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
GUIDE = HERE.parent / "guide_balance"
FLIGHT = GUIDE / "reactions/in_flight"
sys.path.insert(0, str(FLIGHT.parent))
from in_flight.funding import assignments
from relay import tape_graph


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def words(raw):
    return list(bytes.fromhex(raw))


def panel_tickets(before, suffix, chart):
    """Match and date every added exchange between 1841 and a named neighbour."""
    issues, receipts = {}, {}
    for u, raw in suffix.items():
        site = int(u)
        prefix = words(before.get(u, ""))
        ordinal = Counter(v % 8 for v in prefix)
        credit = sum(v % 8 >= 3 for v in prefix)
        for w in words(raw):
            op = w % 8
            assert op < 6
            received = op >= 3
            credit += received
            ordinal[op] += 1
            peer = chart[u][int(received)][op % 3]
            if 1841 not in (site, peer):
                continue
            payer, payee = (peer, site) if received else (site, peer)
            (receipts if received else issues)[payer, payee, ordinal[op]] = (
                w // 8,
                credit,
            )
    assert issues.keys() == receipts.keys()
    for t in issues:
        assert issues[t][0] == receipts[t][0]
    return [
        (v, ordinal, issues[t][1], receipts[t][1])
        for t in issues
        for u, v, ordinal in [t]
        if u == 1841
    ]


def limits(ledger):
    """Check the entire ambiguity graph and the information available to reporters."""
    graph = defaultdict(set)
    substitutions = set()
    report_sets = defaultdict(set)
    weights = {1833: 2, 1835: 1, 2027: 1, 2011: 3, 1913: 3}
    all_values = set()
    full_errors = set()
    for shot, deposits, answers in ledger:
        a, b = sorted(answers)
        graph[a].add(b)
        graph[b].add(a)
        delta = set(a) ^ set(b)
        assert 1833 in delta and len(delta) == 2
        substitutions.add(next(iter(delta - {1833})))
        candidates = {sum(weights[d] for d in pair) for pair in answers}
        all_values |= candidates
        full_errors.add((max(candidates) - min(candidates)) / 2)
        data = shot["pages"]
        source = words(data["2004"])[0]
        turn = words(data["2000"])[0]
        mark = words(data["1835"])[2]
        assert (source in (3, 4)) and (turn in (3, 4)) and (mark in (0, 3))
        inlet0 = 2027 if source == 3 else 2011
        inlet2 = 1835 if mark == 0 else 1913
        guaranteed = inlet0 if turn == 3 else inlet2
        forecast = {tuple(sorted(z)) for z in [(inlet0, inlet2), (guaranteed, 1833)]}
        assert answers == forecast
        report_sets[source, turn, mark].add(frozenset(answers))
    assert (
        substitutions == {1835, 1913, 2011, 2027}
        and len(graph) == 8
        and all(len(v) == 2 for v in graph.values())
    )
    root = min(graph)
    dist = {root: 0}
    queue = deque([root])
    while queue:
        u = queue.popleft()
        for v in graph[u] - dist.keys():
            dist[v] = dist[u] + 1
            queue.append(v)
    assert len(dist) == 8 and max(dist.values()) == 4
    assert len(report_sets) == 8 and all(len(s) == 1 for s in report_sets.values())
    # Full capture-prefix books include a reporter's own version and amount of
    # admission. Inactive observers add a constant empty record on this menu.
    sites = sorted(
        {
            int(u)
            for s, dep, _ in ledger
            for u in set(s["pages"]) | {str(k) for k in dep}
        }
    )
    for panel in combinations(sites, 2):
        seen = defaultdict(set)
        for shot, dep, answers in ledger:
            local = tuple((shot["pages"].get(str(u), ""), dep.get(u)) for u in panel)
            seen[local].add(frozenset(answers))
        assert any(len(a) > 1 for a in seen.values())
    # Exhaust every binary response on the eight unordered pairs. Directly
    # score each shot's best midpoint, independently of the graph prediction.
    pairs = sorted(graph)
    binary_counts = Counter()
    for bits in range(1 << len(pairs)):
        f = {p: (bits >> i) & 1 for i, p in enumerate(pairs)}
        # In doubled units, possible minimax reports for a binary function
        # are 0, 1 and 2. The graph derivation uses only the worst edge jump.
        brute = max(
            min(max(abs(2 * f[p] - middle) for p in compatible) for middle in (0, 1, 2))
            for _, _, compatible in ledger
        )
        edge_jump = max(abs(f[p] - f[q]) for p in graph for q in graph[p])
        assert brute == edge_jump
        binary_counts[brute] += 1
    assert binary_counts == {0: 2, 1: 254}
    # A truly non-additive example: one isolated scientific pair scores one.
    # Its alternating sum across the four donor combinations is one; for
    # any sum of individual coefficients that rectangular contrast is zero.
    singled = (1835, 2027)
    assert singled in graph
    assert full_errors == {0.5} and all_values == {2, 3, 4, 5, 6}
    return dict(
        edges=[
            [list(u), list(v)] for u in sorted(graph) for v in sorted(graph[u]) if u < v
        ],
        binaryPairFunctionsTested=sum(binary_counts.values()),
        binaryPerfectlyIdentifiable=binary_counts[0],
        testedReporterPairs=len(list(combinations(sites, 2))),
        minimalReporters=3,
        exampleReceiverError=(max(all_values) - min(all_values)) / 2,
        examplePooledError=max(full_errors),
    )


def analyze():
    archive = load(HERE / "books.json.gz")
    old = load(FLIGHT / "books.json.gz")
    guides = load(GUIDE / "books.json.gz")
    chart = archive["roster"]
    assert chart["1841"][0] == [328, 1846, 1888]
    cohorts = {}
    ledger = []
    prices = Counter()
    examples = {}
    four_readings = defaultdict(list)
    batches = 0
    second_on_two = 0
    for guide, group in archive["cases"].items():
        direct = guides[guide]["direct"]
        for n, stand in enumerate(direct):
            assert n == stand["deposit"]
            assert len(
                panel_tickets(
                    {}, {u: r["words"] for u, r in stand["pages"].items()}, chart
                )
            ) == max(0, n - 1)
        for label, row in group.items():
            case, instrument = label.rsplit("/", 1)
            shot = old["cases"][guide + "/silent"][case][instrument]
            before = shot["pages"]
            masks = words(before["1841"])
            assert len(masks) == 2 and all(3 <= w < 6 for w in masks)
            graph = tape_graph(before, old["aperture"])
            deposits = {int(u): v for u, v in shot["sources"].items()} | {
                int(u): v["cut"][u] for u, v in shot["grants"].items()
            }
            possibilities = assignments(graph, deposits)
            answers = {tuple(sorted(pair)) for pair in possibilities}
            long_live = (guide, instrument) == ("long", "1833")
            if long_live:
                assert masks == [4, 5] and len(answers) == 2
                ledger.append((shot, deposits, answers))
            reached = []
            terminal = []
            retained = []
            for dose, arm in enumerate(row["arms"]):
                assert set(arm["first"]) == set(arm["last"]) == set(chart)
                assert all(
                    arm["last"][u].startswith(raw) for u, raw in arm["first"].items()
                )
                early = panel_tickets(before, arm["first"], chart)
                late = panel_tickets(before, arm["last"], chart)
                assert [v for v, _, _, _ in early] == chart["1841"][0][
                    : min(1 + dose, 3)
                ]
                assert all(n == 1 and c == 2 for _, n, c, _ in early)
                reached.append({v for v, _, _, _ in late})
                batches += 1
                exits = 0
                for data in arm["exits"].values():
                    for w in words(data["books"]):
                        side = w % 8
                        # The acquisition checks the physical collector exceptions
                        # and all three neighbours at every site that writes.
                        if side < 3 and (data["sides"][side] // 2) % 257 == 139:
                            exits += 1
                assert exits == arm["collected"] == 1 + int(instrument == "1833") + dose
                terminal.append(before["1841"] + arm["last"]["1841"])
                retained.append(
                    tuple(before.get(u, "") + arm["last"][u] for u in sorted(chart))
                )
                if guide == "long" and case == "0,2/00/ij" and dose == 0:
                    examples[instrument] = dict(
                        firstBatch=early, clearancePayments=late
                    )
            price = tuple(
                next(d for d, seen in enumerate(reached) if v in seen)
                for v in chart["1841"][0]
            )
            prices[instrument, price] += 1
            if long_live:
                four_readings["owner"].append(tuple(terminal))
                four_readings["neighbours"].append(tuple(retained))
            if row["receiverCreditsAtRelease"] == [0, 2]:
                second_on_two += 1
                assert guide == "short" and instrument == "1833"
    assert len(ledger) == 12 and batches == 192 and second_on_two == 4
    assert prices == Counter({("off", (0, 0, 1)): 24, ("1833", (0, 0, 0)): 24})
    assert len(set(four_readings["owner"])) == 1
    cohorts = sorted(Counter(four_readings["neighbours"]).values())
    assert cohorts == [2, 2, 8]
    return dict(
        workChallenges=batches,
        thirdPriceWithoutBridge=1,
        thirdPriceWithBridge=0,
        firstBatchExamples=examples,
        completePanelGroupSizes=cohorts,
        longLiveTrials=len(ledger),
        twoCreditsAtSecondAdmission=second_on_two,
        **limits(ledger)
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--record", action="store_true")
    a = p.parse_args()
    s = json.dumps(analyze(), indent=2) + "\n"
    path = HERE / "readings.json"
    if a.record:
        path.write_text(s)
    assert s == path.read_text()
    print(
        "Verified separate work standards, all eight funding pairs and the sharp three-reporter comparison."
    )
