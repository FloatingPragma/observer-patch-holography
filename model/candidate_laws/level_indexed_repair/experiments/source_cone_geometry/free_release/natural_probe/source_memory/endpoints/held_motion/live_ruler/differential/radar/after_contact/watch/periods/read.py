"""Compare true separate same-door pilot emissions with the original science payments."""

from pathlib import Path
from runpy import run_path
from fractions import Fraction

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE.parent / "read.py"))
load, graph = W["load"], W["graph"]
GATES = {
    2: (258, 281, 2),
    4: (258, 281, 4),
    8: (258, 281, 6),
    103: (123, 106, 12),
    867: (381, 356, 12),
    877: (213, 214, 12),
}


def chain_after(parents, pages, chart, path):
    matched = {p: n for n, preds in parents.items() for p in preds if n[0] != p[0]}
    h = path[0][0]
    slot = 0
    land = []
    for sender, port, v in path:
        assert sender == h
        issue = next(i for i, w in enumerate(pages[h][slot:], slot + 1) if w % 8 < 3)
        assert pages[h][issue - 1] % 8 == port and pages[h][issue - 1] & 8
        h, slot = matched[sender, issue]
        assert h == v and pages[h][slot - 1] & 8
        land.append((h, slot))
    return land


def run():
    data = load(HERE / "books.json.gz")
    old = load(HERE.parents[1] / "books.json.gz")
    source = load(W["SOURCE"] / "late.json.gz")["2"]
    chart = {int(h): v for h, v in source["chart"].items()}
    rows = []
    for prep in ("direct", "caught"):
        native = old["cases"][prep]
        path, _ = W["MAIN"]["R"]["flight"](
            native["flights"]["258"], 258, chart, source["sink"]
        )
        for cut, (r, k, length) in GATES.items():
            if cut >= len(path) or path[cut - 1][2] != r:
                assert str(cut) not in data[prep]
                continue
            case = data[prep][str(cut)]
            target = path[cut : cut + length]
            rec = case["branch"]
            zero, rbook = graph(rec["bare"])
            pure, pp = graph(rec["pilot"])
            actual, pages = graph(rec["combined"])
            assert all(not b & 16 for p in rbook.values() for b in p)
            assert all(not b & 8 for p in pp.values() for b in p)
            clean = chain_after(zero, rbook, chart, target)
            observed = chain_after(actual, pages, chart, target)
            start = case["start"][str(r)][1]
            if prep == "caught":
                assert [h for h, _ in observed] == [281, 286]
                print("source off", cut, [h for h, _ in observed])
                continue
            assert all(h != r for h, _ in clean[:-1]) and clean[-1][0] == r
            assert clean[-1][1] == 2  # One departure, one science return.
            assert observed[-1][0] == r
            index = observed[-1][1]
            op = 3 + chart[r][1].index(k)
            ticks = [i for i, b in enumerate(pages[r], 1) if b % 8 == op and b & 16]
            control_ticks = [
                i for i, b in enumerate(pp[r], 1) if b % 8 == op and b & 16
            ]
            assert ticks
            # Contiguous local receipts make one receiving sweep: a payment
            # above the retained unit schedules at least one intervening issue
            # at the next eligible visit.
            a = index - 1
            while a > 0 and pages[r][a - 1] % 8 >= 3:
                a -= 1
            b = index
            while b < len(pages[r]) and pages[r][b] % 8 >= 3:
                b += 1
            group = [i for i in ticks if a < i <= b]
            assert len(group) == 1
            pulse = ticks.index(group[0]) + 1
            lo = sum(i < index for i in ticks)
            equal = index in ticks
            assert (lo, equal) == {
                2: (0, True),
                4: (1, False),
                8: (3, False),
                103: (6, False),
                867: (6, False),
                877: (6, False),
            }[cut]
            control = []
            for parents, books, marks in (
                (actual, pages, ticks),
                (pure, pp, control_ticks),
            ):
                sends = []
                for idx in marks[:pulse]:
                    (src,) = [u for u in parents[r, idx] if u[0] == k]
                    pos = src[1]
                    assert books[k][pos - 1] % 8 == chart[k][0].index(r)
                    paid = sum(w % 8 < 3 for w in books[k][:pos])
                    age = sum(w % 8 >= 3 for w in books[k][:pos])
                    sends.append((paid, age))
                assert all(y[0] - x[0] == 3 for x, y in zip(sends, sends[1:]))
                control.append(sends)
            assert [x for x, _ in control[0]] == [x for x, _ in control[1]]
            print(
                cut,
                r,
                k,
                "pulse",
                pulse,
                "strictly before",
                lo,
                "coincident",
                equal,
                "src dates",
                control,
                "science ordinary/with pilot credit",
                start + 1,
                start + sum(i % 8 >= 3 for i in pages[r][:index]),
            )
            rows.append((cut, length, pulse, lo, equal, control))
    assert len(rows) == 6
    first, second, third, *held = rows
    ratio = Fraction(first[1], first[2])
    assert second[1] == ratio * second[2] and third[1] == ratio * third[2]
    assert all(length == pulse * ratio for _, length, pulse, *_ in held)
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
