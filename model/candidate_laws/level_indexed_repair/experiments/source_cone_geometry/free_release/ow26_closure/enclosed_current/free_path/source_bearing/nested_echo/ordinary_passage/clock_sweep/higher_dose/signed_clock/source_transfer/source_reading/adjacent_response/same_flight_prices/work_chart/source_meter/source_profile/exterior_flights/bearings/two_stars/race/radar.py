"""Predict two marked answers from earlier exterior readings, then price their bearings."""

from collections import Counter, defaultdict
from graphlib import TopologicalSorter
from itertools import combinations
from math import acos, degrees, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
Z = run_path(str(HERE / "curvature.py"))
F, C = Z["F"], Z["C"]
E = run_path(str(HERE.parents[2] / "read.py"))
P = E["P"]
RADIAL = run_path(str(HERE.parent / "sky/radial.py"))
ARCHIVE = "c6b0dcb3b911f6781ad5b0f25bb4ec106dfd5c75398e33d38119164ae0e165a0"
PREFIX = "f55636e5dae5a9c1e484e27cc1f25e041381d1658ec7cd4703c91b793488bdd9"
A, B, CONTROL = "3,3,0,0,0", "4,1,1,0,0", "4,0,1,0,1"
LAUNCH = {81: 22, 33: 50}
REFERENCE = {81: (108, 54), 33: (52, 16), 16: (7, 33)}
BUDGET = 2880


def forecast(prefix):
    """Recover two sources without reading their funding labels or the new shots."""
    here = HERE.parents[3]
    decoder = run_path(str(here / "read.py"))
    archive = E["load"](here / "books.json.gz")
    doors = {int(u): v for u, v in archive["enrolled"].items()}
    table = P["codebook"](doors)
    initial = table[decoder["query_code"](archive["opening_queries"], doors)]
    stock, hand, roster, sink, _ = P["PRIOR"]["input_opening"]()
    route = P["PRIOR"]["BASE"]["BASE"]["local_route"]
    paths = {}
    for reading in archive["cases"].values():
        outside = {str(u): reading["science"].get(str(u), "") for u in P["OUTSIDE"]}
        profile, _, _ = decoder["decode"](
            outside, reading["queries"], initial, table, doors
        )
        if profile not in ((3, 3, 0), (4, 1, 1)):
            continue
        label = E["F"]["label"]((*profile, 0, 0))
        assert label not in paths
        assert all(prefix[label][k].endswith(v) for k, v in reading["science"].items())
        _, s, h = P["settle"]((*profile, 0), stock, hand, roster, sink)
        paths[label] = {u: route(u, roster, sink, s, h) for u in (*LAUNCH, 52)}
    assert set(paths) == {A, B}
    # The previously enrolled routed replacement is a control, not a third decode.
    replacement = E["load"](HERE.parents[2] / "books.json.gz")["replacement"]
    assert all(prefix[CONTROL][k].endswith(v) for k, v in replacement.items())
    paths[CONTROL] = paths[A]
    return paths


def load():
    prefix = Z["load"]("gateway_prefix.json.gz", PREFIX)
    paths = forecast(prefix)
    panels = F["PRIOR"]["load"]("books.json.gz", F["PRIOR"]["DIGEST"])
    old = E["load"](HERE.parent / "books.json.gz")["pairs"]
    archive = Z["load"]("radar.json.gz", ARCHIVE)
    assert archive.keys() == panels.keys() == paths.keys()
    assert archive[A] == archive[CONTROL]
    for label, panel in panels.items():
        roster = {int(k): v for k, v in panel["roster"].items()}
        sink = panel["sink"]
        cases = {int(k): v for k, v in archive[label].items()}
        assert cases.keys() == LAUNCH.keys()
        cases[52] = old[label]["52/7"]["shots"][0]
        assert cases[52]["grant"] == [52, 68, 1]
        for u, case in cases.items():
            walk, _ = F["R"]["route"](u, case["books"], roster, sink)
            assert walk == paths[label][u] and walk[-1] == 118
        yield label, prefix[label], roster, sink, cases, paths[label]


def reports(books, roster, sink, readers):
    """Compute passive reports from the local words and kth matched tickets."""
    edges = TopologicalSorter()
    sends, receipts = {}, {}
    for u, tape in books.items():
        count = Counter()
        for i, op in enumerate(tape):
            assert 0 <= op < 6
            v = roster[u][op >= 3][op % 3]
            event = (u, i)
            edges.add(event)
            if i:
                edges.add(event, (u, i - 1))
            if v == sink:
                continue
            count[op] += 1
            a, b = (u, v) if op < 3 else (v, u)
            ledger = sends if op < 3 else receipts
            key = a, b, count[op]
            assert key not in ledger
            ledger[key] = event
    assert sends.keys() == receipts.keys()
    incoming = {receipts[k]: v for k, v in sends.items()}
    for b, a in incoming.items():
        edges.add(b, a)
    traces = defaultdict(list)
    known = {}
    for event in edges.static_order():
        u, i = event
        row = known[(u, i - 1)].copy() if i else dict.fromkeys(readers, 0)
        if event in incoming:
            prior = known[incoming[event]]
            for peer in readers:
                row[peer] = max(prior[peer], row[peer])
            if u in readers:
                row[u] += 1
                for v in readers - {u}:
                    traces[f"{u}/{v}"].append(row[v])
        known[event] = row
    return traces


def check_mark(case, u, launch, long):
    marks = case["marks"]

    # A common mark, read through 37 since 16 and 20 cannot be paired directly.
    def report(reader, peer, credit):
        return marks[f"{reader}/{peer}"][credit - 1] if credit else 0

    def seen_at_16(credit):
        return report(37, 20, report(16, 37, credit))

    hit = next(j for j in range(1, len(marks["16/37"]) + 1) if seen_at_16(j) >= 18)
    assert hit == 82 + long and report(16, 37, hit) == 16
    assert report(37, 20, 15) < 18 == report(37, 20, 16)
    assert report(20, 37, 18) == 15 and report(20, u, 18) == launch
    panel = range(launch, launch + 3)
    assert [report(u, 20, i) for i in panel] == [16, 18, 18]
    assert [report(u, 16, i) for i in panel] == [81, 82, 84]
    replies = [seen_at_16(report(u, 16, i)) for i in panel]
    assert replies == [16, 16 if long else 18, 18]
    return hit, launch + replies.index(18)


def angle(center, bids, roster):
    arms = roster[center][0]
    assert set(arms) == set(roster[center][1])
    homes = {str(h) for h in [center, *arms]}
    assert bids.keys() == homes and all(r.keys() == homes for r in bids.values())

    def issues(payer, observer):
        word = bytes.fromhex(bids[str(payer)][str(observer)])
        assert max(word) < 6
        return sum(word.count(i) for i in range(3))

    def squared(i, j):
        return issues(i, i) + issues(j, j) - issues(i, j) - issues(j, i)

    r = [squared(center, j) for j in arms]
    size = 3 * BUDGET
    gram = RADIAL["forecast"]([RADIAL["Q"](t, size) for t in r])
    errors = []
    answer = None
    for i, j in combinations(range(3), 2):
        prediction = r[i] + r[j] - 2 * size * gram[i][j]
        actual = squared(arms[i], arms[j])
        assert abs(actual - prediction) <= 12
        errors.append(int(abs(actual - prediction)))
        if {arms[i], arms[j]} == set(REFERENCE[center]):

            def theta(d):
                return degrees(acos((r[i] + r[j] - d) / (2 * sqrt(r[i] * r[j]))))

            answer = (theta(prediction), theta(actual))
    assert answer and abs(answer[0] - answer[1]) < 0.03
    return (r, answer, errors)


def earlier_comparison():
    """Pair 21 after training. The threshold here is the fresh receipt at 18."""
    rows = Z["load"]("books.json.gz", Z["U"]["R"]["DIGEST"])
    assert set(rows) == {A, B, CONTROL}
    for row in rows.values():
        for payer, expected in ((33, [103, 106]), (52, [105, 106])):
            trial = row[f"21-{payer}-1"]
            marks = trial["marks"]["18/7"]
            assert marks["7"] == expected
            assert marks["18"][0] == (141 if payer == 33 else 140)
            assert next(i for i, a in enumerate(expected, 141) if a >= 104) == (
                142 if payer == 33 else 141
            )


def check():
    earlier_comparison()
    local, prices = {}, {}
    errors = []
    for label, prefix, roster, sink, cases, paths in load():
        long = label == B
        for u, launch in LAUNCH.items():
            case = cases[u]
            assert case["funding"] == {str(u): [[2 * launch, [1]]], "16": [], "20": []}
            books = C["joined"](prefix, [case["books"]])
            expected = reports(books, roster, sink, {u, 16, 20, 37})
            for k, values in case["marks"].items():
                assert expected[k] == values
            # Compare the entire signed history. Retain the launcher's reports too.
            word = bytes.fromhex(prefix[str(u)])
            assert len(word) == 2 * launch and sum(op >= 3 for op in word) == launch
            signatures = (
                [books[h] for h in (u, 16, 20, 37)],
                case["marks"][f"{u}/16"],
                case["marks"][f"{u}/20"],
            )
            assert local.setdefault(u, signatures) == signatures

            walk = paths[u]
            i = walk.index(16)
            first = walk.index(u, 1)
            j = walk.index(u, i + 1)
            assert walk.index(20) < min(i, first) and walk.count(20) == 1
            assert not {5, 12, 25}.intersection(walk[: j + 1])
            if long:
                assert first < i < j
            else:
                assert i < first == j
            assert walk[1] == REFERENCE[u][0]
            assert first == (34 if u == 81 else 26) - 6 * long
            assert (i, j) == (
                (25 + 6 * long, 34 + 6 * long) if u == 81 else (21, 26 - 2 * long)
            )
            assert (walk[i - 1], walk[j - 1]) == (
                REFERENCE[16][long],
                REFERENCE[u][long],
            )
            hit, answer = check_mark(case, u, launch, long)
            bearings = []
            for h, end, credit in ((16, i, hit), (u, j, answer)):
                survey = case["surveys"][str(h)]
                actual, _ = F["R"]["route"](u, survey["through"], roster, sink)
                assert actual == walk[: end + 1]
                tape = C["joined"](prefix, [survey["through"]])[h]
                assert sum(op >= 3 for op in tape) == credit
                r, pair, residuals = angle(h, survey["bids"], roster)
                if h == u:
                    assert prices.setdefault(u, (r, pair)) == (r, pair)
                errors.extend(residuals)
                bearings.append(tuple(round(x, 5) for x in pair))
            print(
                label,
                u,
                "credit at 16 and reply",
                hit,
                answer,
                "angles (predicted, observed)",
                bearings,
            )
    assert len(errors) == 36 and max(errors) == 5
    print("All 36 chords agree within 5 counts in 8640.")
    return max(errors)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
