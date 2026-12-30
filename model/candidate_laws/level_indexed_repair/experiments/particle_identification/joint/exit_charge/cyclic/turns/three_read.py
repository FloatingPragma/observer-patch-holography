"""Decode fresh receivers in isolation. Independently follow the three paid rings."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "release_read.py"))
HARMONICS = run_path(str(HERE / "harmonics.py"))
GROUP = HARMONICS["GROUP"]


def panel(data, books, side):
    readings = []
    for j, (_, arms) in enumerate(data["layout"]):
        pair = arms[side*2:side*2+2]
        positions = []
        for i, detector, pilot in pair:
            row = data["roster"][str(detector)][1]
            arrival = 3 + row.index(data["rims"][j][i])
            mark = 3 + row.index(pilot)
            page = bytes.fromhex(books[str(detector)])
            assert page.count(mark) == 7 and len(page) == 8 and page.count(arrival) == 1
            positions.append(page.index(arrival))
        if not j:
            table = GROUP["LAB"]["PREDICTED"][side]
        else:
            table = [tuple(map(int, row[4][side*2:side*2+2])) for row in LAB["OPEN"]]
        readings.append(table.index(tuple(positions)))
    return tuple(readings)


def product(word):
    value = GROUP["ONE"]
    for c in word:
        if c == "B":
            value = GROUP["mul"](value, GROUP["MINUS"])
        value = GROUP["mul"](value, GROUP["LIFTS"][c])
    return value


def audit(data, case, word, reverse, offsets=None):
    book = LAB["Ledger"](data, case)
    rings = [LAB["Ring"](book, ring, rim) for (ring, _), rim in
             zip(data["layout"], data["rims"], strict=True)]
    first = rings[0]
    for _ in range(3):
        first.stop("2")
    for ring, header in zip(rings[1:], ("02234", "022345"), strict=True):
        for t in header:
            ring.flight(t)
        assert ring.done()

    for letter in word:
        if letter == "A":
            first.stop("2")
            continue
        book.mark(data["pilots"])
        exits = []
        order = range(6) if offsets is None else (3, 0, 1, 5, 4, 2)
        for i in order:
            exits.append(first.flight(i))
            book.mark(data["pilots"])
        assert sorted(exits) == list(range(6))
        # Count marks by the independently reconstructed exits.
        if offsets is None:
            u = (1 - exits.index(2)) % 3
            v = (-exits.index(0) - exits.index(1)) % 3
        else:
            a, b = offsets
            u = (1 + exits.index(0) + exits.index(3) + a + b) % 3
            v = (1 + exits.index(0) - exits.index(3) + a - b) % 3
        first.stop("5")
        sequence = "V"*v+"U"*u if reverse else "U"*u+"V"*v
        for c in sequence:
            for ring in rings[1:]:
                ring.blocks(c)

    # Each worker's issue book determines its next door. Check that the
    # closing surveys restore all of them, including the two unreported exits.
    def cuts():
        return tuple(book.sent[u] % 3 for ring in rings for u in ring.ring)

    before = cuts()
    for j, ring in enumerate(rings):
        arms = data["layout"][j][1]
        assert all(not book.count[receiver] for _, receiver, _ in arms)
        ports = {i: receiver for i, receiver, _ in arms}
        pilots = [p for _, _, p in arms]
        book.mark(pilots)
        for t in ("103245" if j else "012345"):
            exit_index = ring.flight(t)
            if exit_index in ports:
                assert book.pay(ring.rim[exit_index]) == ports[exit_index]
            book.mark(pilots)
    book.finish(case["stops"])
    assert before == cuts()
    return before


def main():
    data = json.loads(gzip.decompress((HERE / "three.json.gz").read_bytes()))
    plan = (HERE / "THREE_PLAN.md").read_text(encoding="utf-8")
    base = [""] + plan.split("```text\n")[1].splitlines()[0].split()
    trials = {p+c for p in base for c in "AB"} | {""}
    extra = {"ABBABAAB", "BAABABBA"}
    assert len(trials) == 241 and not trials.intersection(extra)
    results, openings = {}, {}
    for tag in ("forward", "reverse"):
        assert set(data[tag]) == trials | extra
        results[tag] = {}
        for word, case in data[tag].items():
            x = panel(data, case["books"], 0)
            assert panel(data, case["books"], 1) == x
            results[tag][word] = x
            cut = audit(data, case, word, tag == "reverse")
            assert openings.setdefault(x, cut) == cut
    assert len(set(openings.values())) == len(openings) == 120
    ordinary, reversed_order = results["forward"], results["reverse"]
    assert ordinary[""] == ordinary["AAAAA"] == (4, 0, 1)
    assert ordinary["BBBBB"] == (4, 4, 7)
    assert ordinary["ABBABAAB"] == (4, 1, 4) and ordinary["BAABABBA"] == (4, 7, 0)
    assert ordinary["AABAB"] == ordinary["BAAA"] == reversed_order["BAAA"] == (0, 6, 7)
    assert reversed_order["AABAB"] == (0, 1, 6)
    assert len({reversed_order[w] for w in trials}) == 113
    assert len({(ordinary[w], reversed_order[w]) for w in trials}) == 214

    frames = {product(s): ordinary[s] for s in base}
    assert len(frames) == len(set(frames.values())) == 120
    assert {s: frames[product(s)] for s in trials | extra} == ordinary
    for g, x in frames.items():
        y = frames[GROUP["mul"](g, GROUP["MINUS"])]
        assert x[0] == y[0] and x[1] != y[1] and x[2] != y[2]
    assert [len({t[:i] for t in frames.values()}) for i in (1, 2, 3)] == [5, 40, 120]
    # Repeat the exact frequency check, with the first reading starting at 4.
    HARMONICS["check"]({g: t[0] for g, t in frames.items()})
    print("Both panels read 120 triples and all 240 next turns. Reversing the drives gives 113.")
    return frames


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
