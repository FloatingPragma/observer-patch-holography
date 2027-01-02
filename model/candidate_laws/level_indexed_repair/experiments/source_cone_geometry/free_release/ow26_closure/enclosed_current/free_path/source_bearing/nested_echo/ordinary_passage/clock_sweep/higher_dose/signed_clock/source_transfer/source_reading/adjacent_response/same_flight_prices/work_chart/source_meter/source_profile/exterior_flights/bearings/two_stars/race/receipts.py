"""Can news from 33 serve as a local interval ruler for 52?"""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "balance.py"))
R = D["R"]
DIGEST = "3451af4d6f43fc872cb23cb283e1e4cc2bcb8703a51c19007b21287dc060fb44"


def baseline(prefix, roster):
    """Price only receipt 33 to receipt 34 at 52, before all three launches."""
    w = R["C"]["joined"](prefix, [])
    assert w[52][64:67] == bytes([4, 2, 3])
    assert sum(x >= 3 for x in w[52][:65]) == 33
    assert roster[52] == [[79, 35, 33], [33, 35, 79]]
    assert roster[33] == [[52, 16, 54], [16, 52, 54]]
    assert w[33][94:96] == bytes([4, 0])
    assert w[52][:66].count(2) == w[33][:95].count(4) == 11
    assert w[33][:96].count(0) == w[52][:67].count(3) == 16
    return Counter(
        [
            (52, 33, 11),
            (33, 52, 16),
            (35, 52, 33, bytes(w[52][:64])),
            (52, 33, 52, bytes(w[33][:94])),
        ]
    )


def receipt_test(bills, paths, ref):
    """The comparison at 16 needs only its next interval and the four shared tickets."""
    starts = []
    for u in (81, 33):
        p = paths[u]
        x, y, z = D["split"](p, 16)
        _, i, j, _ = D["split"](p, 52)
        assert p[x : i + 1] == [16, 7, 18, 35, 52]
        assert i < j < y < z if u == 81 else i < y < z < j
        starts.append(bills[u](x, i))
    assert starts[0] == starts[1] and D["group"](starts[0]) == (4, 4)
    x81, x33, dx = D["transfer"](bills, paths, (81, 33), 16)
    u81, u33 = [bills[u](*D["split"](paths[u], 52)[1:3]) for u in (81, 33)]
    extra = x81 + u33
    extra.subtract(x33 + u81)
    assert (
        min(extra.values()) >= 0 and dx <= extra and D["group"](extra - dx) == (10, 10)
    )

    def last(bill, n):
        clean = Counter()
        for key, count in bill.items():
            if len(key) == 3:
                clean[key[:2]] += count
            else:
                a, b, c, word = key
                clean[a, b, c, word.replace(bytes([6]), b"")[-n:]] += count
        return clean

    assert last(ref, 3) == last(u81, 3) and last(ref, 4) != last(u81, 4)


def observe(label, prefix, roster, sink, cases, panel, old):
    for u, case in cases.items():
        books = R["C"]["joined"](prefix, [case["books"]])
        derived = R["reports"](books, roster, sink, {52, 7, 33, 35, 79, 16})
        reports = panel[str(u)]
        for key, marks in reports.items():
            assert derived[key] == marks
        for k in ("16/33", "33/16"):
            assert reports[k] == old[str(u)][k]
        at52 = reports["52/33"]
        assert at52[32:34] == [46, 48]
        if u == 52:
            assert at52[34:36] == [50 if label == R["B"] else 49, 51]
            assert reports["33/52"][50] == 35
        else:
            sender = roster[52][1][books[52][68] - 3]
            assert sender == (79 if u == 81 else 33)
            end = {79: 51, 33: 53}[sender]
            assert at52[34:37] == [50, 50, end]
            assert reports["52/7"][32:37] == [93, 93, 93, 96, 96]
            assert reports["33/16"][50] == 82 and reports["33/16"][52] == 84
            assert reports["33/52"][end - 1] == 36
            assert books[52][70:73] == bytes([4, 2, 3])
            assert sum(op >= 3 for op in books[52][:71]) == 36


def price(key, mode, marks):
    if len(key) == 3:
        return 1
    a, b, c, word = key
    signed = word.replace(bytes([6]), b"")
    move = a, b, c
    if b == 52:

        def shift(index):
            if mode == "four":
                return 0
            if mode == "ordinary":
                return 60
            # Current report at the first turn, previously stored bit at the second.
            assert marks[index] in (49, 50)
            return 40 if marks[index] == 49 else 80

        before = sum(op >= 3 for op in signed)
        if move == (35, 52, 33):
            if signed[-4:] == bytes([4, 0, 5, 1]):
                return 77
            return 117 - shift(before) if max(signed[-2:]) < 3 else 37
        if move == (33, 52, 79) and signed[-4:] == bytes([0, 1, 4, 2]):
            return 1 + shift(before - 1)
    return {
        (35, 18, 35): 13,
        (52, 33, 16): 13,
        (52, 79, 110): 25,
        (56, 83, 114): 201,
        (16, 29, 16): 57,
        (56, 83, 110): 193,
    }.get(move, 1)


def check():
    panels = R["Z"]["load"]("receipts.json.gz", DIGEST)
    old = R["Z"]["load"](
        "partners.json.gz",
        "48b231877748523f0e40c263ef82a3e8fe0a3e4fc985e388bc5f3018bb495b70",
    )
    control, groups, errors = (
        {},
        defaultdict(lambda: defaultdict(list)),
        defaultdict(list),
    )
    flipped = Counter()
    for label, prefix, roster, sink, cases, paths in R["load"]():
        panel = panels[label]
        observe(label, prefix, roster, sink, cases, panel, old[label])
        ref = baseline(prefix, roster)
        bills = {u: D["history"](prefix, roster, p) for u, p in paths.items()}
        if label != R["B"]:
            receipt_test(bills, paths, ref)
        for u, case in cases.items():
            p = paths[u]
            _, i, j, _ = D["split"](p, 52)
            target = bills[u](i, j)
            if u == 52:
                assert p[i : j + 1] == [52, 33, 52]
                assert control.setdefault("echo", (ref, target)) == (ref, target)
                for key in ("52/7", "52/35", "52/79", "33/16", "33/52"):
                    trace = panel["52"][key]
                    assert control.setdefault(key, trace) == trace
            marks = panel[str(u)]["52/33"]
            begin = 34 if u == 52 else 35
            prediction = Q(marks[begin + 1] - marks[begin], marks[33] - marks[32])
            words = R["C"]["joined"](prefix, [case["books"]])
            for mode in ("four", "ordinary", "reported"):

                def cost(bill):
                    return sum(n * price(key, mode, marks) for key, n in bill.items())

                assert cost(ref) == 80
                ratio = Q(cost(target), cost(ref))
                errors[mode].append(abs(ratio - prediction))
                if u != 52 or mode == "reported":
                    assert ratio == prediction
                if label != R["B"]:
                    for home, launches, duration in (
                        (16, (81, 33), 60),
                        (83, (33, 52), 200),
                    ):
                        if u in launches:
                            a, b, c = D["split"](p, home)[:3]
                            assert (
                                cost(bills[u](a, b)) == cost(bills[u](b, c)) == duration
                            )

                start = {}
                for pos, (a, b) in enumerate(zip(p, p[1:]), 1):
                    start[a] = pos - 1
                    if b in start:
                        base = sum(x >= 3 for x in bytes.fromhex(prefix[str(b)]))
                        key = bytes(
                            D["T"]["receipt_word"](
                                words[b], base + p[1 : pos + 1].count(b)
                            )
                        )
                        bill = bills[u](start[b], pos, from_issue=True)
                        groups[mode][b, key].append(cost(bill))
                        if mode == "reported":
                            diff = [
                                price(k, mode, [49] * len(marks))
                                - price(k, mode, [50] * len(marks))
                                for k in bill.elements()
                            ]
                            assert sum(diff) == 0
                            flipped[sum(v != 0 for v in diff)] += 1
            print(
                label,
                u,
                "33 advances",
                marks[begin : begin + 2],
                "relative reading",
                prediction,
            )
    assert flipped == {0: 280, 2: 18}
    x, y, z = (panels[R[k]]["52"]["52/33"] for k in ("A", "B", "CONTROL"))
    assert x == z and [
        i for i, (left, right) in enumerate(zip(x, y, strict=True), 1) if left != right
    ] == [35]
    for table in groups.values():
        assert len(table) == 59 and sum(map(len, table.values())) == 298
        assert all(len(set(values)) == 1 for values in table.values())
    assert max(errors["ordinary"]) == Q(1, 4) and max(errors["reported"]) == 0
    print(
        "Best worst error on the carried ratios is 1/4 without the extra report and zero with it."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
