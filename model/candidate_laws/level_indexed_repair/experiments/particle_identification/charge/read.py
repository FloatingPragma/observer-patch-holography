"""Read the mod-three signal using only prespecified sites and new paid directions."""

from collections import Counter
from itertools import product
from pathlib import Path
import argparse
import gzip
import json

HERE = Path(__file__).resolve().parent


def solve(rows, width):
    """Reduce the equations then enumerate the one remaining coefficient up to sign."""
    matrix = [row.copy() for row in rows]
    pivots = []
    for col in range(width):
        r = len(pivots)
        pos = next((i for i in range(r, len(matrix)) if matrix[i][col]), None)
        if pos is None:
            continue
        matrix[r], matrix[pos] = matrix[pos], matrix[r]
        a = matrix[r][col]
        matrix[r] = [(a * x) % 3 for x in matrix[r]]
        for i, row in enumerate(matrix):
            if i != r and row[col]:
                matrix[i] = [(x - row[col] * y) % 3 for x, y in zip(row, matrix[r])]
        pivots.append(col)
    if len(pivots) == width:
        return None
    (free,) = set(range(width)) - set(pivots)
    result = [0] * width
    result[free] = 1
    for i, c in enumerate(pivots):
        result[c] = -matrix[i][free] % 3
    assert all(sum(a * b for a, b in zip(result, r)) % 3 == 0 for r in rows)
    return result


def calibrate(d):
    support, sites = set(d["support"]), set(d["sites"])
    assert len(support) == 36 and len(sites) == 85
    headers = [{int(k): v[0] for k, v in r.items()} for r in d["rosters"]]
    doors = headers[0]
    assert all(headers[1][u] == doors[u] and len(set(doors[u])) == 3 for u in sites)
    adjacent = {v for u in support for v in doors[u]}
    assert support.isdisjoint(adjacent)
    drains = set(d["outlets"])
    assert drains == {v for v in adjacent if v // 2 % 257 == 139}
    assert sites == support | (adjacent - drains)
    for u in support:
        assert all(u in doors[v] for v in doors[u] if v not in drains)
    order = sorted(support)

    def equation(v):
        return [int(v in doors[u]) for u in order]

    rows = [equation(v) for v in sorted(adjacent - drains)]
    vector = solve(rows, len(support))
    assert vector and all(vector)
    q = dict(zip(order, vector))
    # Choose the laboratory orientation with the lower of the two nonzero
    # reference donors positive. Its magnitude was fixed by the reduction.
    first = min(path[0] for path in d["paths"] if path[0] in q)
    q = {u: q[first] * a % 3 for u, a in q.items()}
    assert Counter(q.values()) == {1: 18, 2: 18}
    for v in drains:
        assert solve([*rows, equation(v)], len(support)) is None
    offsets = {}
    for u in sites:
        b = [0]
        for v in doors[u]:
            b.append((b[-1] + q.get(u, 0) - q.get(v, 0)) % 3)
        assert b.pop() == 0
        offsets[u] = b
    return q, offsets


def read_meter(probe, offsets):
    assert set(probe["grants"]) == set(offsets) and len(probe["grants"]) == len(offsets)
    total = 0
    for u, table in offsets.items():
        words = bytes.fromhex(probe["books"][str(u)])
        first = next(w % 8 for w in words if w % 8 < 3)
        total += table[first]
    return total % 3


def verify(stage, roster, stocks, last):
    stocks.update(stage["grants"])
    sent, got = Counter(), Counter()
    for key, raw in stage["books"].items():
        u = int(key)
        doors, incoming = roster[key]
        for b in bytes.fromhex(raw):
            k, tag = b % 8, b // 8
            assert k < 6
            if k < 3:
                if u in last:
                    assert (last[u] + 1) % 3 == k
                last[u] = k
                sent[u, doors[k], tag] += 1
                stocks[u] -= 1
            else:
                got[incoming[k - 3], u, tag] += 1
                stocks[u] += 1
            assert stocks[u] >= 0
    terminal = Counter({a: n for a, n in sent.items() if a[1] // 2 % 257 == 139})
    assert sent == got + terminal and all(0 <= n <= 1 for n in stocks.values())
    return sent, sum(terminal.values())


def single_receiver(d):
    # Post hoc search on the three single emissions, projected to actual
    # incoming side in physical order. Withhold the doubled and empty arms.
    roster = d["rosters"]
    candidates = set(roster[0]) & set(roster[1])
    for trial in d["cases"].values():
        for event in [*trial["stages"], trial["task"], trial["noise"]]:
            if event:
                candidates.difference_update(event["books"])

    def trace(u, priority, later, name):
        trial = d["cases"][f"{priority}/{later}/{name}"]
        return bytes.fromhex(trial["probe"]["books"].get(u, ""))

    def incoming(u, priority, later, name):
        doors, slots = roster[priority][u]
        return "".join(
            str(doors.index(slots[w % 8 - 3]))
            for w in trace(u, priority, later, name)
            if w % 8 >= 3
        )

    menu = ("neutral", "plus", "minus")
    hits = []
    for u in sorted(candidates):
        table = {
            name: [incoming(u, r, l, name) for r, l in product(range(2), repeat=2)]
            for name in menu
        }
        for n in range(1, min(len(s) for row in table.values() for s in row) + 1):
            seen = [{s[:n] for s in row} for row in table.values()]
            if sum(map(len, seen)) == len(set.union(*seen)):
                hits.append(
                    (n, int(u), {k: [v[:n] for v in row] for k, row in table.items()})
                )
                break
    credit, receiver, calibration = min(hits)
    assert (credit, receiver) == (19, 32674309)
    for r in (0, 1):
        assert trace(str(receiver), r, 0, "minus") == trace(
            str(receiver), r, 0, "other"
        )
    return dict(
        quietCandidates=len(candidates),
        receiver=receiver,
        credit=credit,
        incomingSides=calibration,
        repeatedMinusMatchesAtBothPriorities=True,
    )


def transfer(d, calibration):
    hold = json.loads(gzip.decompress((HERE / "held.json.gz").read_bytes()))
    assert calibrate(hold) == calibrate(d)
    _, offsets = calibrate(hold)
    u = str(calibration["receiver"])
    labels = {s: k for k, words in calibration["incomingSides"].items() for s in words}
    outcomes = {}
    checks = Counter()
    for r, l in product(range(2), repeat=2):
        start = f"{r}/{l}/"
        blank = hold["cases"][start + "blank"]
        base = read_meter(blank["probe"], offsets)
        roster = hold["rosters"][r]
        for mode, expected in (("blank", 0), ("neutral", 0), ("plus", 1), ("minus", 2)):
            key = start + mode
            row = hold["cases"][key]
            assert row["stages"] == d["cases"][key]["stages"]
            assert row["task"] == d["cases"][key]["task"]
            assert read_meter(row["probe"], offsets) == (base + expected) % 3
            stock = Counter(hold["parked"])
            last = {}
            for stage in [*row["stages"], row["task"], row["noise"], row["probe"]]:
                if stage is None:
                    continue
                edges, lost = verify(stage, roster, stock, last)
                checks["matched"] += edges.total() - lost
                checks["terminal"] += lost
            if mode == "blank":
                continue
            doors, slots = roster[u]
            raw = bytes.fromhex(row["probe"]["books"].get(u, ""))
            sides = "".join(
                str(doors.index(slots[b % 8 - 3])) for b in raw if b % 8 >= 3
            )
            outcomes[key] = dict(
                prefix=sides[:19],
                credits=len(sides),
                prediction=labels.get(sides[:19], "abstain")
                if len(sides) >= 19
                else "too short",
                earlierReceipts=sum(
                    b % 8 >= 3
                    for b in bytes.fromhex(
                        (row["noise"] or {"books": {}})["books"].get(u, "")
                    )
                ),
            )
    return dict(
        heldCases=len(hold["cases"]), checks=dict(checks), singleReceiver=outcomes
    )


def dose_transfer(d, filename, doses):
    data = json.loads(gzip.decompress((HERE / filename).read_bytes()))
    held = json.loads(gzip.decompress((HERE / "held.json.gz").read_bytes()))
    assert calibrate(data) == calibrate(d)
    q, offsets = calibrate(data)
    assert len(data["cases"]) == 4 * (1 + 3 * len(doses))
    counts = Counter()
    responses = {}
    recordings = []
    for r, l in product(range(2), repeat=2):
        stem = f"{r}/{l}/"
        roster = data["rosters"][r]
        blank = data["cases"][stem + "blank"]
        base = read_meter(blank["probe"], offsets)
        if filename != "shifted.json.gz":
            assert blank == held["cases"][stem + "blank"]
        stocks = Counter(data["parked"])
        last = {}
        for stage in [blank["task"], blank["noise"], blank["probe"]]:
            if stage is not None:
                verify(stage, roster, stocks, last)
                assert all(stocks[u] == 1 for u in offsets)
        for name, delta in (("neutral", 0), ("plus", 1), ("minus", -1)):
            source = data["paths"][delta][0]
            assert q.get(source, 0) == delta % 3
            row = []
            for n in doses:
                case = data["cases"][stem + name + f"/{n}"]
                value = (read_meter(case["probe"], offsets) - base) % 3
                assert value == n * delta % 3
                if row:
                    assert (value - row[-1]) % 3 == delta % 3
                row.append(value)
                if n == 1:
                    original = held["cases"][stem + name]
                    if filename == "doses.json.gz":
                        assert case == original
                    assert (
                        case["stages"] == original["stages"]
                        and case["task"] == original["task"]
                    )
                assert len(case["stages"]) == 1
                assert case["stages"][0]["grants"] == [source] * n
                assert case["task"]["grants"] == blank["task"]["grants"]
                if l:
                    assert case["noise"]["grants"] == blank["noise"]["grants"]
                else:
                    assert case["noise"] is None
                stock = Counter(data["parked"])
                last = {}
                for stage in [
                    *case["stages"],
                    case["task"],
                    case["noise"],
                    case["probe"],
                ]:
                    if stage is None:
                        continue
                    edges, lost = verify(stage, roster, stock, last)
                    counts["terminal"] += lost
                    counts["matched"] += edges.total() - lost
                    assert all(stock[u] == 1 for u in offsets)
                recordings.append((r, l, case["probe"]["books"], value))
            responses[stem + name] = row
    return (
        dict(funded=len(recordings), blanks=4, checks=dict(counts), scores=responses),
        recordings,
        data["rosters"],
    )


def separators(recordings, rosters):
    # Allow the most favourable possible lookup of each observer's full
    # incoming side word, including its length. A collision at unequal
    # scores rules out every prefix at that observer on this menu.
    available = set().union(*(books for _, _, books, _ in recordings))
    unique = []
    complete = []
    known = []
    for u in sorted(available, key=int):
        all_incoming, full, settings = {}, {}, {}
        for r, l, books, value in recordings:
            word = bytes.fromhex(books.get(u, ""))
            sides = ()
            if word:
                doors, slots = rosters[r][u]
                sides = tuple(doors.index(slots[b % 8 - 3]) for b in word if b % 8 >= 3)
            all_incoming.setdefault(sides, set()).add(value)
            full.setdefault((r, word), set()).add(value)
            settings.setdefault((r, l, word), set()).add(value)
        if all(len(v) == 1 for v in all_incoming.values()):
            unique.append(int(u))
        if all(len(v) == 1 for v in full.values()):
            complete.append(int(u))
        if all(len(v) == 1 for v in settings.values()):
            known.append(int(u))
    return dict(
        probeStations=len(available),
        fullIncomingSeparators=unique,
        completeProbeSeparatorsWithPriority=complete,
        completeProbeSeparatorsWithBothSettings=known,
    )


def ladder(d):
    main, train, charts = dose_transfer(d, "doses.json.gz", range(1, 13))
    scores = separators(train, charts)
    main.update(scores)
    combined = train.copy()
    tables = {}
    for u in scores["completeProbeSeparatorsWithPriority"]:
        tables[u] = {(r, books.get(str(u), "")): value for r, _, books, value in train}
    assert sorted(tables) == [32674317, 32676864, 32676868, 32676871]
    for filename, doses in (("more", range(13, 17)), ("shifted", range(1, 13))):
        result, held, new = dose_transfer(d, filename + ".json.gz", doses)
        result["frozenLookup"] = {}
        for u, table in tables.items():
            counts = Counter()
            for r, _, books, value in held:
                hit = table.get((r, books.get(str(u), "")))
                counts[
                    "abstain"
                    if hit is None
                    else "correct"
                    if hit == value
                    else "incorrect"
                ] += 1
            result["frozenLookup"][u] = dict(counts)
        main[filename] = result
        combined.extend(held)
        for a, b in zip(charts, new):
            assert all(k not in a or a[k] == v for k, v in b.items())
            a.update(b)
    main["pooled"] = separators(combined, charts)
    return main


def carried(d, q, offsets):
    """Locate the reading at every handoff of each verified single path."""
    rows = {}
    for path in d["paths"]:
        values = [q.get(u, 0) for u in path]
        assert values[1:] == [0, 2] + [0] * 11
        hand = [0]
        for u, v in zip(path, path[1:]):
            h = d["rosters"][0][str(u)][0].index(v)
            b = offsets.get(u, [0] * 3)
            hand.append((hand[-1] + b[(h + 1) % 3] - b[h]) % 3)
        assert all((s + t) % 3 == values[0] for s, t in zip(values, hand))
        rows[path[0]] = dict(stock=values, hands=hand)
    return rows


def bystanders(d):
    """Independently count the absorbed grants, all common tickets and subsequent probes."""
    obs = json.loads(gzip.decompress((HERE / "bystanders.json.gz").read_bytes()))
    assert calibrate(obs) == calibrate(d)
    q, offsets = calibrate(d)
    cases = obs["cases"]
    assert len(cases) == 60
    stats = Counter()
    traces = []
    path = d["paths"][0]
    assert obs["targets"] == [min(d["outlets"]), max(d["outlets"])]
    for pair in obs["groups"]:
        assert [q.get(u, 0) for u in pair] == [0, 1]
        assert set(pair).isdisjoint(path)
    for r, tag in product(range(2), repeat=2):
        stem = f"{r}/{tag}/"
        zero = read_meter(cases[stem + "-1/-1/empty"][-1], offsets)
        for mode in ("empty", "direct", "flight"):
            reference = cases[stem + f"-1/-1/{mode}"]
            for a, b in [(-1, -1), *product((0, 1), repeat=2)]:
                stages = cases[stem + f"{a}/{b}/{mode}"]
                observed = (read_meter(stages[-1], offsets) - zero) % 3
                assert observed == (0 if a < 0 else a + b)
                assert stages[1:3] == reference[1:3]
                stock = Counter(obs["parked"])
                last = {}
                payments = []
                for stage in stages:
                    edges, lost = verify(stage, obs["rosters"][r], stock, last)
                    payments.append(edges)
                    stats["terminal"] += lost
                    stats["matched"] += edges.total() - lost
                    assert all(stock[u] == 1 for u in offsets)
                sources = [] if a < 0 else [obs["groups"][0][a], obs["groups"][1][b]]
                assert stages[0]["grants"] == sources
                assert payments[0] == Counter(
                    (u, v, 0) for u, v in zip(sources, obs["targets"])
                )
                assert (
                    stages[1]["grants"]
                    == dict(empty=[], direct=[path[-1]], flight=[path[0]])[mode]
                )
                assert stages[2]["grants"] == [path[-1]]
                flight = Counter((u, v, tag) for u, v in zip(path, path[1:]))
                assert payments[1] == (flight if mode == "flight" else Counter())
                work = Counter([(path[-1], d["payee"], tag if mode == "flight" else 0)])
                assert payments[2] == (Counter() if mode == "empty" else work)
                if mode == "flight" and not tag and a >= 0:
                    assert stages[1] == d["cases"][f"{r}/0/neutral"]["stages"][0]
                    assert stages[2] == d["cases"][f"{r}/0/neutral"]["task"]
                    traces.append((r, 0, stages[3]["books"], observed))
    # Even the length of each full ordered probe book is available to
    # the single-station decoder. Two first issues already suffice.
    cardinalities = []
    witnesses = [pair[1] for pair in obs["groups"]]
    for priority in range(2):
        grouped = [(words, t) for r, _, words, t in traces if r == priority]
        available = set().union(*(words for words, _ in grouped))
        counts = Counter(
            len({words.get(u, "") for words, _ in grouped}) for u in available
        )
        assert counts == {1: 137, 2: 28}
        assert len({words["32676871"] for words, _ in grouped}) == 1
        cardinalities.append(dict(counts))
        for words, t in grouped:
            bits = []
            for u, outlet in zip(witnesses, obs["targets"]):
                door = obs["rosters"][priority][str(u)][0].index(outlet)
                first = next(b % 8 for b in bytes.fromhex(words[str(u)]) if b % 8 < 3)
                bits.append((first - door) % 3)
            assert max(bits) <= 1 and sum(bits) == t
    return dict(
        settings=len(cases),
        checks=dict(stats),
        pairedDonors=obs["groups"],
        firstIssueWitnesses=witnesses,
        distinctBooksPerObserver=cardinalities,
        targets=obs["targets"],
        unmarkedFlight=separators(traces, obs["rosters"]),
        byNeighbour=[
            dict(priority=r, value=t, book=words.get("32676871", ""))
            for r, _, words, t in traces
        ],
    )


def score():
    d = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    q, offsets = calibrate(d)
    cases = d["cases"]
    expected = dict(
        neutral=0,
        plus=1,
        minus=2,
        opposite=0,
        serial=0,
        reverse=0,
        double=2,
        triple=0,
        other=1,
        mixed=2,
        blank=0,
        marked=1,
        local=0,
    )
    assert len(cases) == 52
    scores = {}
    stats = Counter()
    for rev, later in product((0, 1), repeat=2):
        prefix = f"{rev}/{later}/"
        blank = cases[prefix + "blank"]
        zero = read_meter(blank["probe"], offsets)
        roster = d["rosters"][rev]
        same = {}
        for mode, predicted in expected.items():
            key = prefix + mode
            trial = cases[key]
            # Decode the fresh census before opening any of the earlier notebooks.
            value = (read_meter(trial["probe"], offsets) - zero) % 3
            assert value == predicted
            scores[key] = value
            previous = trial["stages"] + [trial["task"]]
            if later:
                previous.append(trial["noise"])
                assert trial["noise"]["grants"] == blank["noise"]["grants"]
            weighted = sum(q.get(u, 0) for block in previous for u in block["grants"])
            assert weighted % 3 == value
            stocks = Counter(d["parked"])
            last = {}
            flights = []
            for block in [*previous, trial["probe"]]:
                payments, loss = verify(block, roster, stocks, last)
                stats["terminal"] += loss
                stats["matched"] += payments.total() - loss
                assert all(stocks[u] == 1 for u in offsets)
                flights.append(payments)
            if mode in ("neutral", "plus", "minus", "marked"):
                tag = int(mode == "marked")
                path = d["paths"][predicted]
                assert trial["stages"][0]["grants"] == [path[0]]
                assert flights[0] == Counter(
                    (u, v, tag) for u, v in zip(path, path[1:])
                )
                assert flights[1] == Counter([(path[-1], d["payee"], tag)])
                books = trial["stages"][0]["books"]
                # On this side of the merger every issue and receipt is compared.
                same[mode] = ([books[str(h)] for h in path[3:]], trial["task"]["books"])
            if mode == "blank":
                assert not flights[0]
            elif mode == "local":
                assert not flights[0] and flights[1] == Counter(
                    [(d["paths"][0][-1], d["payee"], 0)]
                )
        assert same["plus"] == same["neutral"] == same["minus"]
        assert same["marked"] != same["neutral"]
    local = single_receiver(d)
    return dict(
        settings=len(scores),
        checks=dict(stats),
        responseByMode=expected,
        singleObserver=local,
        changedHands=transfer(d, local),
        doseTransfer=ladder(d),
        alongPath=carried(d, q, offsets),
        bystanders=bystanders(d),
        supportedWeights=q,
        probeSites=len(offsets),
        nullity=1,
        restoredOutletNullity=0,
        transferCount=len(d["paths"][0]) - 1,
        commonContacts=len(d["paths"][0]) - 3,
        possibleBlocks=(20 * 4**192 // 257) - 7,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = score()
    data = json.dumps(result, indent=2, sort_keys=True) + "\n"
    out = HERE / "readings.json"
    if args.write:
        out.write_text(data)
    assert out.read_text() == data
    print(result["settings"], "exposures", result["checks"], result["responseByMode"])
