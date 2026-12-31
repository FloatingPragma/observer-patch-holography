"""Forecast remote bids from prior books and compare the entire relevant signed past."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "range_check.py"))
C, P = F["C"], F["P"]
BUYERS = (27, 44, 69, 96, 46, 71)
LEGS = ((27, 44), (69, 96), (46, 71))
# Initial issues, multiplicity in the unaided forecast, work numerators, later issues.
EXPECTED = {
    307: (0, 174, (12, 12, 12), [382, 429, 399, 329, 354, 331]),
    313: (0, 9, (11, 11, 13), [451, 437, 407, 357, 441, 374]),
    115: (1, 7, (11, 12, 14), [428, 455, 453, 329, 408, 331]),
    127: (7, 11, (12, 11, 14), [430, 443, 455, 399, 402, 369]),
    268: (3, 1, (12, 13, 12), [380, 427, 397, 380, 352, 382]),
    229: (1, 2, (13, 13, 12), [460, 429, 428, 351, 405, 345]),
    67: (83, None, (12, 11, 14), [358, 361, 355, 347, 316, 317]),
}


def read_chart(data):
    assert data["sink"] == 6452
    return {int(k): [[-1 if v == data["sink"] else v for v in doors], priority]
            for k, (doors, priority) in data["chart"].items()}


def counts(chart, books):
    C["tickets"](chart, books)
    return Counter({int(k): sum(x < 3 for x in bytes.fromhex(raw))
                    for k, raw in books.items()})


def learn(chart, panels):
    """One or more receipts, issues or grants leave exactly one resident at settlement."""
    occupied, first = {}, {}
    for n, panel in panels.items():
        for buyer, packet in panel.items():
            assert packet["purchase"][::2] == [int(buyer), int(n)]
            sent = counts(chart, packet["books"])
            for k, raw in packet["books"].items():
                u = int(k)
                tape = bytes.fromhex(raw)
                initial = 1 + 2*sent[u] - len(tape) - int(n)*(k == buyer)
                assert initial in (0, 1) and occupied.setdefault(u, initial) == initial
                exits = [x for x in tape if x < 3]
                if exits:
                    phase = first.setdefault(u, exits[0])
                    assert all(x == (phase+i) % 3 for i, x in enumerate(exits))
    return occupied, first


def follow(z, chart, occupied, first, before):
    """Count marginal issues. Keep zero counts in before for silent catches."""
    delta = Counter()
    u = z
    while u != -1:
        if not occupied[u] and u not in before:
            break
        door = (first[u] + before[u] + delta[u]) % 3
        delta[u] += 1
        u = chart[u][0][door]
    return delta


def prices(vectors):
    return tuple(vectors[i][i]+vectors[j][j]-vectors[i][j]-vectors[j][i] for i, j in LEGS)


def past(chart, books, final):
    """Include the receipt at the endpoint and trace every earlier receipt to its issue."""
    index = C["tickets"](chart, books)
    u, v, ordinal = final
    cuts = {v: index[u, v][ordinal-1][1]+1}
    work = [v]
    while work:
        station = work.pop()
        seen = Counter()
        for op in bytes.fromhex(books[str(station)])[:cuts[station]]:
            if op < 3:
                continue
            payer = chart[station][1][op-3]
            seen[payer] += 1
            end = index[payer, station][seen[payer]-1][0]+1
            if end > cuts.get(payer, 0):
                cuts[payer] = end
                work.append(payer)
    return {u: bytes.fromhex(books[str(u)])[:end] for u, end in cuts.items()}


def witness(chart, books, pair):
    buyer, start, left, right = pair
    nodes = set(start[:2]) | {v for v, _ in left+right}
    index = {(a, b): k for a, b, k, _ in P["passages"](chart, books, nodes, True)}
    ends, terms = [], []
    for steps in (left, right):
        at = start
        for v, j in steps:
            nxt = at[1], v, j
            terms.append(index[at, nxt])
            at = nxt
        ends.append(at)
    assert ends[0] == ends[1] and ends[0][1] == buyer
    return past(chart, books, ends[0]), terms


def forecast():
    original = C["R"]["load"]("range_pulses.json.gz",
                               "aac2af329ea6427a07186d5a8d5053e20b9096693204add1808e1288d5c552f5")
    chart = read_chart(original)
    occupied, first = learn(chart, original["panels"])
    assert (len(occupied), len(first)) == (272, 233)
    base = original["panels"]["6"]
    old = {i: counts(chart, base[str(i)]["books"]) for i in BUYERS}
    assert prices(old) == (12, 12, 12)
    protected = set()
    for pair in (F["VIA_96"], F["VIA_71"]):
        history, _ = witness(chart, base[str(pair[0])]["books"], pair)
        protected.update(history)
    assert protected == {12, 27, 31, 44, 46, 69, 71, 96, 98, 129}
    assert all(occupied[u] for u in protected)

    classes = Counter()
    selected = {}
    for z in sorted(occupied):
        prior = follow(z, chart, occupied, first, Counter())
        clean = protected.isdisjoint(set(prior) | {z})
        if not clean and z != 67:
            continue
        predicted = {}
        for i in BUYERS:
            both = old[i] + follow(z, chart, occupied, first, old[i])
            assert all(both[v] >= amount for v, amount in prior.items())
            predicted[i] = both - prior
        nums = prices(predicted)
        if clean:
            classes[nums] += 1
        if z in EXPECTED:
            assert clean == (z != 67)
            selected[z] = prior, predicted
            size, _, lengths, totals = EXPECTED[z]
            assert nums == lengths and sum(prior.values()) == size
            assert [sum(predicted[i].values()) for i in BUYERS] == totals
    assert classes == {v[2]: v[1] for v in EXPECTED.values() if v[1]}
    assert sum(classes.values()) == 204 and selected.keys() == EXPECTED.keys()
    return chart, base, selected


def main():
    chart, base, selected = forecast()
    remote = C["R"]["load"]("remote.json.gz",
                             "396c5e5f6a41c9bc520442f3e5478e095aaaa9668721503d5b586a499a2245f7")
    for v, ports in read_chart(remote).items():
        assert chart.setdefault(v, ports) == ports
    assert set(map(int, remote["cases"])) == set(selected)
    measured = {}
    for z, (prior, predicted) in selected.items():
        case = remote["cases"][str(z)]
        prep, trials = case["prior"], case["trials"]
        assert prep["purchase"][::2] == [z, 1]
        assert counts(chart, prep["books"]) == prior
        assert set(map(int, trials)) == set(BUYERS)
        actual = {}
        for i in BUYERS:
            trial, old = trials[str(i)], base[str(i)]
            assert trial["purchase"][::2] == [i, 6]
            assert trial["purchase"][1] == old["purchase"][1] + len(prep["books"].get(str(i), ""))//2
            actual[i] = counts(chart, trial["books"])
            assert actual[i] == predicted[i]
        measured[z] = prices(actual)
        for pair in (F["VIA_96"], F["VIA_71"]):
            key = str(pair[0])
            earlier, terms = witness(chart, base[key]["books"], pair)
            clean = set(earlier).isdisjoint({z, *map(int, prep["books"])})
            assert clean == (z != 67)
            if clean:
                assert trials[key]["purchase"] == base[key]["purchase"]
                assert witness(chart, trials[key]["books"], pair) == (earlier, terms)
            else:
                end = (44, 69, 2) if key == "69" else (46, 27, 2)
                assert past(chart, trials[key]["books"], end) != earlier
        print(z, measured[z])
    for i, high, low in ((1, 268, 127), (2, 313, 229)):
        assert measured[high][i] > measured[high][0]
        assert measured[low][i] < measured[low][0]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
