"""Find two spendable arrivals locally and independently score the terminal work and controls."""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PI = HERE.parents[3]
old = run_path(str(HERE.parent / "contacts.py"))
standard = old["STANDARD"]
load = standard["load"]
signed = run_path(str(PI / "joint/exit_charge/return_clock/read.py"))
pairs = list(combinations_with_replacement(range(6), 2))


def tail(full, prefix):
    assert prefix.keys() <= full.keys()
    remaining = {}
    for u, word in full.items():
        paid = prefix.get(u, "")
        assert word.startswith(paid)
        if len(word) > len(paid):
            remaining[u] = word[len(paid) :]
    return remaining


def decode(frame, stock, sites, chart):
    stock = stock.copy()
    double = []
    sent, heard = Counter(), Counter()
    for name, raw in frame.items():
        u = int(name)
        doors, payers = chart[str(sites[u])]
        for credit, word in enumerate(bytes.fromhex(raw), 1):
            assert 0 <= word < 6
            if word < 3:
                assert stock[u] >= 2
                v = sites.index(doors[word])
                stock[u] -= 1
                sent[u, v] += 1
            else:
                v = sites.index(payers[word - 3])
                stock[u] += 1
                heard[v, u] += 1
                if u < 6 and stock[u] == 3:
                    double.append((u, credit))
    assert sent == heard
    return stock, double, sent


def endpoints(stock, count):
    assert stock[:6] == [1] * 6 and stock[12:] == [0] * 12
    assert all(x in (0, 1) for x in stock[6:12])
    result = tuple(i for i, x in enumerate(stock[6:12]) if x)
    assert len(result) == count
    return result


def assays(archive, sites, chart):
    caught = []
    for i, tries in enumerate(archive):
        assert len(tries) in (2, 3)
        assert all(x == {"books": {}, "status": 8} for x in tries[:-1])
        u = sites[6 + i]
        entry = tries[-1]
        assert entry["status"] == 0
        pages = {int(k): bytes.fromhex(raw) for k, raw in entry["books"].items()}
        (word,) = pages[u]
        assert word < 3
        v = chart[str(u)][0][word]
        assert pages == {u: bytes([word]), v: bytes([3 + chart[str(v)][1].index(u)])}
        if len(tries) == 2:
            caught.append(i)
    return tuple(caught)


def main():
    records = load(standard["PAIRED"] / "books.json.gz")
    controls = load(HERE / "controls.json.gz")
    sites, chart = records["sites"], records["chart"]
    weights = signed["effective_meter"](sites[:12])
    assert weights[:6] == [Fraction(1, 3)] * 3 + [Fraction(-1, 3)] * 3
    baseline = [1] * 6 + [0] * 18
    recurrent = set(old["RING"]["panels"]()[0])
    groups = Counter()
    whole = Counter()
    payee_pairs = Counter()
    signs = Counter()
    flags = {False: set(), True: set()}
    positive = None
    assert set(controls) == {f"{n}/{a}" for n in range(729) for a in range(3)}
    for label, (encounter, separated) in controls.items():
        n, a = map(int, label.split("/"))
        b = a + 3
        start = baseline.copy()
        start[a] += 1
        start[b] += 1
        assert weights[a] + weights[b] == 0
        full = records["pairs"][n][pairs.index((a, b))]
        stock, doubles, pays = decode(full, start, sites, chart)
        ends = endpoints(stock, 2)
        met = bool(doubles)
        assert met == bool(encounter)
        if met:
            v = encounter["worker"]
            cut, firsts, _ = decode(encounter["prefix"], start, sites, chart)
            expected = baseline.copy()
            expected[v] += 2
            assert cut == expected and len(firsts) == 1 and firsts[0][0] == v
            one, two = encounter["substitutes"]
            assert tail(full, encounter["prefix"]) == two
            at_vertex = bytes.fromhex(two[str(v)])
            assert (
                len(at_vertex) >= 2
                and max(at_vertex[:2]) < 3
                and at_vertex[1] == (at_vertex[0] + 1) % 3
            )
            settled, _, _ = decode(two, cut, sites, chart)
            assert (
                endpoints(settled, 2)
                == ends
                == assays(encounter["assays"], sites, chart)
            )
            cut[v] -= 1
            settled, _, _ = decode(one, cut, sites, chart)
            assert set(endpoints(settled, 1)) <= set(ends)
        for order, serial in zip(((a, b), (b, a)), separated, strict=True):
            assert all(
                full.get(str(i), "") == serial.get(str(i), "") for i in range(6, 24)
            )
            first, second = order
            before = records["singles"][n][first]
            cold = baseline.copy()
            cold[first] += 1
            mid, events, debits = decode(before, cold, sites, chart)
            endpoints(mid, 1)
            assert not events
            mid[second] += 1
            after, events, rest = decode(tail(serial, before), mid, sites, chart)
            assert not events and endpoints(after, 2) == ends and debits + rest == pays
        flags[met].add(ends)
        angular = (ends[0] - a) % 3 if ends[1] == ends[0] + 3 else 3
        is_whole_pair = {weights[6 + i] for i in ends} == {-1, 1}
        for population in ["all", "recurrent"] if n in recurrent else ["all"]:
            groups[population, a, met, angular] += 1
            whole[population, met, is_whole_pair] += 1
            payee_pairs[population, a, ends, met] += 1
            if met:
                x, y = (weights[6 + i] for i in ends)
                kind = (
                    "same sign"
                    if x * y > 0
                    else "cancelling"
                    if x + y == 0
                    else "opposite unequal"
                )
                signs[population, kind] += 1
        if met and is_whole_pair and positive is None:
            positive = (label, sites[v], firsts[0][1], [sites[i + 6] for i in ends])
    assert flags[True] <= flags[False]
    for pop in ("all", "recurrent"):
        for a in range(3):
            row = tuple(groups[pop, a, True, i] for i in range(4))
            assert row == ((5, 9, 1, 55) if pop == "all" else (4, 4, 0, 33))
        odds = [
            Fraction(k, k + payee_pairs[pop, axis, pair, False])
            for (group, axis, pair, has_vertex), k in list(payee_pairs.items())
            if group == pop and has_vertex
        ]
        assert max(odds) == (Fraction(10, 29) if pop == "all" else Fraction(2, 5))
        assert [
            signs[pop, kind] for kind in ("same sign", "cancelling", "opposite unequal")
        ] == ([88, 78, 44] if pop == "all" else [54, 45, 24])
        print(
            pop,
            "opposed-sign whole-unit catches with / without a meeting:",
            whole[pop, True, True],
            whole[pop, False, True],
        )
    print("Example (opening/axis, witness, local entry, catchers):", positive)
    print(
        "Distinct catcher pairs, with and without a meeting:",
        len(flags[True]),
        len(flags[False]),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
