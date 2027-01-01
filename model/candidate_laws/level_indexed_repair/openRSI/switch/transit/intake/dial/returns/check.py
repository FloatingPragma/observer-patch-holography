"""Predict the timing tests at 186 and find the minimum monotone window."""

from collections import Counter, defaultdict, deque
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
EDGE = run_path(str(HERE.parent / "edge.py"))
READ, TEST, CLOSE = EDGE["READ"], EDGE["TEST"], EDGE["CLOSE"]
R, Z, S = EDGE["R"], EDGE["Z"], EDGE["S"]
add, reduce_row = EDGE["add"], EDGE["reduce_row"]
CASES = ("A", "0", "5", "14", "B")
EXPECTED = {
    "A": (33, 37),
    "0": (32, 25),
    "5": (33, 25),
    "14": (32, 29),
    "B": (33, 35),
    "low": (33, 32),
}
TAIL = {
    "A": [39, 42, 76, 132, 135],
    "B": [39, 42, 73, 127, 130],
    "0": [38, 41, 63, 92, 95],
    "5": [39, 41, 64, 98, 101],
    "14": [38, 40, 67, 99, 102],
}
PAYERS = (145, 149, 233)
DIRECT = (7, 25, 67, 69, 131)


def archive(name, digest):
    p = HERE / name
    raw = decompress(p.read_bytes()) if p.suffix == ".gz" else p.read_bytes()
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def weighted(table, key, rc, payments):
    net, contacts = Counter(), Counter()
    n, m = EXPECTED[key]
    den = table["denominator"]
    assert den > 0
    weight = 0
    for w, u, i, v, j in table["edges"]:
        assert w and (rc[u, i], rc[v, j]) in payments
        net[v, j] += w
        net[u, i] -= w
        contacts[u, v] += w
        weight += abs(w)
    assert not any(contacts.values())
    target = {(186, 5): m, (186, 11): -m - n, (186, 13): n}
    if key == "B":
        target.update({(3, 161): -n, (3, 162): n})
    if key == "low":
        target.update({(1, 25): n, (1, 26): -n, (2, 32): n, (2, 33): -n})
    assert net == Counter({p: c * den for p, c in target.items()})
    assert weight < 143 * 2 * n * den


def proof(key, panel, tables):
    pred, succ, rc, edges = TEST["register"](panel)
    weighted(tables[key], key, rc, set(edges))
    if key == "B":
        weighted(tables["low"], "low", rc, set(edges))
    basis = {}
    path, root = CLOSE["forest"](edges, basis)

    def gap(i, j, u=186):
        a, b = rc[u, i], rc[u, j]
        assert root[a] == root[b] and a[1] < b[1]
        return add(path[b], path[a], -1)

    def expect(form, n):
        assert not reduce_row(add(form, R, -n), basis), (key, n)

    n, m = EXPECTED[key]
    expect(gap(4, 5), 5)
    expect(gap(7, 8), 1)
    expect(gap(5, 11), n)
    expect(
        add(gap(11, 13), S, -1) if key == "B" else gap(11, 13), 34 if key == "B" else m
    )
    expect(add(gap(28, 29, 110), gap(11, 13), -1), 3 if key == "5" else 2)
    if key == "A":
        expect(add(gap(5, 14), Z, -1), 126)
        expect(add(add(gap(7, 14), Z, -1), gap(13, 14, 145), -1), 111)
    if key == "5":
        expect(add(gap(5, 15), gap(13, 14, 145)), 96)
    if key == "14":
        expect(gap(7, 15), 82)
    if key == "B":
        expect(add(add(add(gap(7, 14), Z, -1), S, -1), gap(13, 14, 145), -1), 106)
        expect(add(add(gap(25, 26, 1), gap(32, 33, 2)), S, -1), 2)
    # Constant prices even on the additional edges through new readers.
    pred, succ, rc, edges, _ = EDGE["expanded"](panel)
    path, root = CLOSE["forest"](edges, {})
    CLOSE["fit"](pred, succ, edges, path, root, signs=(0,))
    dates = [0] + [F(sum(gap(3, i).values()), 2) for i in range(4, 16)]
    assert dates == [0, 1, 6, 8, 20, 21, 32, 36] + TAIL[key]
    return dates


def reports(panel, opening, registered, reverse):
    words, row = panel
    roster = {int(u): v for u, v in row["roster"].items()}
    if reverse:
        roster[27] = [roster[27][0], roster[27][1][::-1]]
    full = {}
    assert set(map(int, opening)) <= words.keys()
    for v, w in words.items():
        first = READ["S"]["answer"](v, bytes.fromhex(opening.get(str(v), "")), roster)
        n, j = row["start"][str(v)][:2]
        assert len(first) == n + j and sum(inc for inc, _ in first) == n
        full[v] = first + w
    pred = TEST["R"]["H"]["graph"](full, row["sink"])
    slots = defaultdict(list)
    for v, w in full.items():
        slots[v].extend((v, i) for i, (inc, _) in enumerate(w) if inc)
    assert len(slots[186]) == 15

    def past(entry):
        return TEST["R"]["reached"](pred, entry)

    marks = [Counter(v for v, i in past(e) if full[v][i][0]) for e in slots[186]]
    assert [m[186] for m in marks] == list(range(1, 16))
    assert slots[186][9] in past(slots[110][27])
    assert slots[110][27] not in past(slots[186][12])
    assert slots[186][12] in past(slots[110][28])
    # Propagate just the registered sources through the full opening and purchase.
    targets = defaultdict(set)
    for a, b in [(186, u) for u in DIRECT] + [(172, u) for u in PAYERS]:
        targets[a].add(b)
        targets[b].add(a)
    later = defaultdict(list)
    for t in pred:
        for p in pred[t]:
            later[p].append(t)
    degree = {t: len(p) for t, p in pred.items()}
    order = [t for t, d in degree.items() if not d]
    for t in order:
        for v in later[t]:
            degree[v] -= 1
            if degree[v] == 0:
                order.append(v)
    assert len(order) == len(pred)
    for u, receivers in targets.items():
        known = {}
        for t in order:
            known[t] = max((known[p] for p in pred[t]), default=0) + int(
                t[0] == u and full[u][t[1]][0]
            )
        for v in receivers:
            pair = f"{u}-{v}" if u % 2 == 0 else f"{v}-{u}"
            trace = registered[pair][str(v)]
            assert trace == [known[t] for t in slots[v][-len(trace) :]]
    for u in DIRECT:
        assert registered[f"186-{u}"]["186"] == [m[u] for m in marks[2:]]
    # Reconstruct the delivered mark of 172 from the three payer reports.
    offers = defaultdict(deque)
    for u in PAYERS:
        values = registered[f"172-{u}"][str(u)]
        i = 0
        for inc, v in words[u]:
            if inc:
                i += 1
            elif v == 186:
                assert i
                offers[u].append(values[i - 1])
        assert i == len(values)
    latest = marks[1][172]
    for (inc, u), mark in zip([w for w in words[186] if w[0]], marks[2:], strict=True):
        latest = max(latest, offers[u].popleft())
        assert latest == mark[172]
    assert not any(offers.values())
    return full[186], marks


def windows(data, dates):
    all_sources = {v for rows in data.values() for m in rows for v in m}
    # Check every source, even if it cannot register directly with 186.
    singles = [
        {v for v in all_sources if len({rows[i][v] for rows in data.values()}) == 5}
        for i in range(15)
    ]
    assert singles == [set() for _ in range(9)] + [
        {12, 25, 98, 131},
        {14, 127, 131, 164},
    ] + [set() for _ in range(4)]
    assert [data[k][9][131] for k in CASES] == [55, 58, 57, 59, 56]
    assert [data[k][10][131] for k in CASES] == [55, 58, 60, 59, 56]
    assert data["A"][:8] == data["14"][:8]
    assert data["A"][:6] == data["5"][:6]
    assert data["A"][9] <= data["14"][9] and data["A"][10] <= data["14"][10]
    for k in CASES:

        def m(i):
            return data[k][i - 1][7] if i > 0 else 0

        def date(i):
            return i + 25 * (m(i) >= 150) + (m(i - 2) >= 152) + (m(i - 2) >= 116)

        def control(i):
            return i + F(53, 2) * (m(i) >= 150)

        assert date(8) - date(7) == control(8) - control(7) == 1
        assert date(11) - date(5) == EXPECTED[k][0]
        assert date(5) - date(4) != 5
        assert control(11) - control(5) == F(65, 2)

    def need(a, i, b, j, width):
        assert i <= j
        return {
            u
            for lag in range(min(width, i))
            for u in data[a][i - lag - 1] - data[b][j - lag - 1]
        }

    assert not need("A", 14, "5", 15, 5)
    assert not need("B", 14, "14", 15, 7)
    assert need("A", 14, "14", 15, 15) == {172}
    sets = [
        need("A", 14, "5", 15, 8),
        need("A", 14, "14", 15, 8),
        need("B", 14, "14", 15, 8),
        need("A", 11, "14", 11, 8),
    ]
    assert sets == [
        {10, 12, 25, 42, 44, 67, 94},
        {172},
        {69},
        {7, 14, 18, 31, 35, 46, 71},
    ]
    assert all(a.isdisjoint(b) for a, b in combinations(sets, 2))
    assert need("B", 14, "14", 15, 9) == {69}
    assert need("A", 14, "5", 15, 15) == sets[0]
    assert need("A", 11, "14", 11, 15) == sets[3]
    assert data["A"][13][172] == 29 and data["14"][14][172] == 28
    # Verify a single monotone decoder on 65 points for each upper bound.
    for width, sources in [
        (6, {7, 25, 67, 69, 172}),
        (8, {7, 67, 69, 172}),
        (10, {7, 67, 172}),
    ]:
        points = []
        for key, row in dates.items():
            for i, t in enumerate(row, 3):
                if width == 6:
                    t = 23 * t - 69 if key == "B" else 28 * t
                else:
                    t -= 20
                points.append((key, i, t))
        for a, i, t in points:
            for b, j, s in points:
                if i <= j and 20 * t - i > 20 * s - j:
                    assert need(a, i, b, j, width) & sources, (width, a, i, b, j, t, s)
    print(
        "Single marks identify all five only at 10 and 11. Six, eight and ten snapshots verified."
    )


def main():
    prior = READ["archive"](
        "marks", "d73dbb50af4aaab50411071d5dc321ef5cb6943ebb35a9089dc849e9f781186b"
    )
    initial = archive(
        "../marks/records.json.gz",
        "b58efe652eb17cc26bb86dfa70ba63d88122272a84db4086db84bdef3cfd852e",
    )
    pairs = archive(
        "pairs.json", "fd6e8cd365c0301022df811c2b5970a2e1d51619da6393420245aec57f95558e"
    )
    tables = archive(
        "sums.json.gz",
        "a723ddb7057f42d680a946bad770832a56adb6d1f08a87ab275ee7eef32b067a",
    )
    assert set(prior) == set(initial) == set(pairs) == {"0", "1"}
    panels = list(TEST["R"]["H"]["panels"]())
    refs = {"A": panels[2], "B": panels[3]}
    refs.update({str(k): p for k, p in TEST["extra"](panels[2])})
    words = set()
    common = {}
    assert pairs["0"] == pairs["1"]
    for mode, tests in prior.items():
        data, dates = {}, {}
        for key in CASES:
            panel = READ["panel"](tests[key], refs[key], mode == "1", key)
            dates[key] = proof(key, panel, tables)
            opening = initial[mode]["opening"]["B" if key == "B" else "A"]
            word, data[key] = reports(
                panel,
                opening,
                {p: rows[key] for p, rows in pairs[mode].items()},
                mode == "1",
            )
            words.add(word)
            sources = (*DIRECT, 172)
            trace = [[m[u] for u in sources] for m in data[key]]
            assert common.setdefault(key, trace) == trace
        assert len(words) == 1 and len(word) == 29
        windows(data, dates)
    # Even with span X/25000 and readout error 1/200 the five bands separate.
    bands = [
        (F(25, 33), F(25, 33)),
        (F(25, 32), F(25, 32)),
        (F(29, 32), F(29, 32)),
        (F(32, 33), F(35, 33)),
        (F(37, 33), F(37, 33)),
    ]
    assert (
        min(b[0] - a[1] for a, b in zip(bands, bands[1:]))
        == F(25, 1056)
        > 2 * (F(143, 25000) + F(1, 200))
    )
    print("Five preparations. Same 29 signed entries. The timing bands stay disjoint.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
