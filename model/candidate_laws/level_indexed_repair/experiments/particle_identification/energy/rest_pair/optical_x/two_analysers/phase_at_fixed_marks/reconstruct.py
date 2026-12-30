"""Recover local originals from the paid contact words, without using a page oracle.

Only a payer's current pages go onto its outgoing contact. Hold those copies in
a FIFO for that directed edge until the corresponding next local receipt.
Eligible events at different sites commute unless joined by a contact or local
book order. Reversing the order in which we visit the books is a control.
"""

from collections import Counter, defaultdict, deque
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
ROUTE = run_path(str(HERE.parent / "read.py"))
X, L = 32676889, 32676876
FILTERS = {
    "empty": (7, 0, 0, 0),
    "AB": (1, 2, 4, 0),
    "AC": (1, 4, 2, 0),
    "both": (1, 2, 1, 4),
    "BC": (2, 4, 1, 0),
}


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def check_row(panel, key, row, route, reference, source_tree, reverse):
    filt = key.split("/")[0]
    trees, charts = panel["trees"], panel["chart"]
    f, first = trees[3][0][-1], panel["first"]
    prefix = route[: route.index(panel["trigger"]) + 1]
    assert not {X, L, f, first}.intersection(prefix)
    mask = defaultdict(int, dict.fromkeys(prefix, 1))
    for tree, inks in zip(
        trees,
        ((1, 2, 4, 0), (2, 4, 8, 0), (2, 4, 8, 0), FILTERS[filt], (2, 4, 8, 0)),
        strict=True,
    ):
        for branch, ink in zip(tree, inks, strict=True):
            mask[branch[0]] = ink
    # The paid source tree pools only a singleton before the cut. The two
    # special clock reporters are absent from that tree and the entire flight.
    ancestry = {u for branch in source_tree for u in branch}
    special = {0, ROUTE["GRID"]["door"](202, 0, 1)[0]}
    assert not special.intersection(ancestry) and not special.intersection(route)
    assert not special.intersection(map(int, charts))
    assert not ancestry.intersection(map(int, row["books"]))
    credits = Counter(prefix[1:])
    pages = defaultdict(dict)
    words = defaultdict(bytearray)
    buffers = defaultdict(deque)
    stock = {f: 0, first: 1, X: reference[str(X)][0] - 1, L: reference[str(L)][0]}
    assert stock[X] == 0 and stock[L] == 1 and not set(row["funds"]).intersection(stock)
    hand = {X: reference[str(X)][1], L: reference[str(L)][1]}
    for u in (f, first):
        assert route.count(u) == 1
        hand[u] = charts[str(u)][0].index(route[route.index(u) + 1])

    def snapshot(u):
        return dict(
            words=words[u].hex(),
            pages=pages[u].copy(),
            known=[0, 0],
            marks=mask[u],
            stock=stock[u],
            door=hand[u],
        )

    filter_cuts = []

    def replay(incoming):
        remaining = {int(u): deque(bytes.fromhex(raw)) for u, raw in incoming.items()}
        # Each reading consumes only its local predecessor and its own sender.
        order = sorted(remaining, reverse=reverse)
        while any(remaining.values()):
            progress = False
            for u in order:
                queue = remaining[u]
                if not queue:
                    continue
                tag, op = divmod(queue[0], 8)
                assert op < 6
                if op < 3:
                    v = charts[str(u)][0][op]
                    assert mask[u] == tag
                    buffers[u, v].append((tag, pages[u].copy()))
                    if u in stock:
                        assert stock[u] > 1 and hand[u] == op
                        stock[u] -= 1
                        hand[u] = (op + 1) % 3
                else:
                    v = charts[str(u)][1][op - 3]
                    if not buffers[v, u]:
                        continue
                    sent, carried = buffers[v, u].popleft()
                    assert sent == tag
                    credits[u] += 1
                    joined = mask[u] | tag
                    if joined != mask[u] and joined.bit_count() == 2:
                        assert str(joined) not in pages[u]
                        pages[u][str(joined)] = [u, credits[u]]
                    mask[u] = joined
                    for slot, origin in carried.items():
                        pages[u].setdefault(slot, origin)
                    if u in stock:
                        stock[u] += 1
                words[u].append(queue.popleft())
                if u == f and op >= 3:
                    filter_cuts.append(snapshot(f))
                progress = True
            assert progress, "Unmatched contact or cyclic local ordering"
        assert not any(buffers.values())

    replay(row["books"])
    assert filter_cuts == row["filter"]
    assert snapshot(first) == row["first"] and snapshot(X) == row["x"]
    result = {s: tuple(origin) for s, origin in pages[X].items()}
    if "onward" in row:
        assert snapshot(L) == row["receiver_before"]
        stock[X] += 1  # The same one funded issue on all illuminated cuts.
        replay(row["onward"])
        assert snapshot(L) == row["receiver"] and pages[L] == pages[X]
    return tuple(sorted(result.items()))


def main():
    work_reference = load(HERE.parent.parent / "books.json.gz")
    original = load(HERE.parent / "books.json.gz")
    bills = set()
    for archive, names in (
        ("books.json.gz", {"empty", "AB", "AC", "both"}),
        ("singleton.json.gz", {"BC"}),
    ):
        data = load(HERE / archive)
        assert set(data) == {"1", "-1"}
        for sense, panel in data.items():
            route = ROUTE["path_and_doors"](int(sense))
            prepared = original[f"{sense}/1"]["src"]
            ref = work_reference[f"{sense}/flight"]["first"]
            classifications = defaultdict(list)
            assert len(panel["rows"]) == 5 * len(names)
            for key, row in panel["rows"].items():
                mode = key.split("/")[0]
                assert mode in names
                forward = check_row(panel, key, row, route, ref, prepared, False)
                backward = check_row(panel, key, row, route, ref, prepared, True)
                assert forward == backward
                if key.endswith("/dark"):
                    assert not forward
                    continue
                classifications[mode].append(forward)
                assert row["x"]["words"] == row["receiver"]["words"] == "7d"
                bills.add(json.dumps(row["work"], sort_keys=True))
            for mode in names:
                expected = {"empty": 4, "AB": 3, "AC": 3, "both": 1, "BC": 4}[mode]
                assert len(classifications[mode]) == 4
                assert len(set(classifications[mode])) == expected
        print(
            archive, "local originals reconstructed on all cases in both visit orders."
        )
    assert len(bills) == 1
    print(
        "All 40 illuminated exposures have byte-identical six-stage colored work bills."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
