"""Recover opposite interval orders without flight dates, identities or launch labels."""

from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "predict.py"))
LAB = run_path(str(HERE.parent / "read.py"))
HOMES = (3, 8, 10, 21, 23, 38)


def local(pages, roster):
    # Encode incoming from v as -(v+1), including the payment from home 0.
    words = {}
    for u in HOMES:
        near, order = roster[u]
        word = bytes.fromhex(pages.get(str(u), ""))
        assert all(x < 6 for x in word)
        words[u] = [near[x] if x < 3 else -1-order[x-3] for x in word]
    return words


def eligible(words):
    return words[3] == [-11, 0, -1, 8, -9, 10] and words[23] == [-39, 40, -41, 10, -11, 38]


def forecast(first_payer):
    return {23: 23, 25: 3}[first_payer]


def order(words):
    """Match only the payments inside the panel. Local entries remain in order."""
    out, into, graph = defaultdict(list), defaultdict(list), defaultdict(list)
    for u, word in words.items():
        for j, v in enumerate(word):
            if j:
                graph[u, j-1].append((u, j))
            if v >= 0 and v in words:
                out[u, v].append((u, j))
            if v < 0 and -1-v in words:
                into[-1-v, u].append((u, j))
    assert out.keys() == into.keys()
    for key, issues in out.items():
        for issue, receipt in zip(issues, into[key], strict=True):
            graph[issue].append(receipt)

    def prior(a, b):
        queue, seen = [a], {a}
        for entry in queue:
            for later in graph[entry]:
                if later not in seen:
                    queue.append(later)
                    seen.add(later)
        return b in seen

    winners = [a for a, b in ((23, 3), (3, 23))
               if prior((a, 0), (b, 0)) and prior((b, 4), (a, 4))]
    return winners


def smallest_panels(words):
    # Keep both readers. Compare all sixteen subsets of the four witnesses.
    results = {}
    for n in range(5):
        for extra in combinations((8, 10, 21, 38), n):
            section = {k: words[k] for k in (3, 23)+extra}
            results[extra] = order(section)
    assert not results[()]
    return {extra: result for extra, result in results.items() if result and
            not any(value and set(other) < set(extra) for other, value in results.items())}


def check():
    _, roster, sink, _ = P["inputs"]()
    load = LAB["load"]
    old = load(HERE.parent / "held.json.gz")[P["KEY"]]
    raw = load(HERE / "flights.json.gz")
    forecasts = load(HERE / "predictions.json.gz")
    assert raw.keys() == forecasts.keys() and forecasts == P["predict"]()
    enrolled, slots = {}, {}
    total = 0
    for label, pages in raw.items():
        u = int(label)
        if u in P["KNOWN"]:
            assert pages == old[f"3/96/{u}"]
        path, _ = LAB["recorded_route"](u, pages, roster, sink)
        assert path == forecasts[label]
        total += len(path)-1
        words = local(pages, roster)
        if not eligible(words):
            continue
        assert u not in (3, 23) and words[10][0] < 0
        payer = -1-words[10][0]
        pick = forecast(payer)
        assert order(words) == [pick]
        minimal = (10,) if pick == 23 else (8, 21, 38)
        assert smallest_panels(words) == {minimal: [pick]}
        assert forecast({25: 23, 23: 25}[payer]) != pick
        marks = {v: [i for i, peer in enumerate(path[1:], 1) if peer == v]
                 for v in (3, 23)}
        other = 3 if pick == 23 else 23
        assert marks[pick][0] < marks[other][0] < marks[other][2] < marks[pick][2]
        enrolled[u] = pick
        slots[u] = marks
    new = Counter(v for u, v in enrolled.items() if u not in P["KNOWN"])
    assert new == {23: 3, 3: 23} and len(enrolled) == 28
    assert {u: enrolled[u] for u in enrolled.keys() & P["KNOWN"]} == {8: 23, 9: 3}
    assert slots[8] == {3: [23, 107, 109], 23: [19, 21, 111]}
    assert slots[9] == {3: [112, 114, 142], 23: [134, 136, 138]}
    assert total == 10432
    print(len(raw), "releases,", total, "transfers. New enclosing intervals", new)
    return enrolled


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions and run without arguments.")
    check()
