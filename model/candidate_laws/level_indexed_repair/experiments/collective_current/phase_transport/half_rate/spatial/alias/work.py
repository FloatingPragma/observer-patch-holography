from itertools import groupby
from collections import Counter
from pathlib import Path
from runpy import run_path
from fractions import Fraction as F

HERE = Path(__file__).resolve().parent
Q = run_path(str(HERE.parents[1] / "independent_time/read.py"))
M = run_path(str(HERE.parents[1] / "work_ruler/read.py"))
archive = Q["load"]()
source = M["load"](M["HERE"].parent / "spatial/books.json.gz")


def normalized(raw, reverse):
    """Compare events by payer slot. Retain complete issue order and payloads."""
    groups = []
    for income, events in groupby(bytes.fromhex(raw), lambda t: t % 8 >= 3):
        if not income:
            groups.append(tuple(events))
        else:
            parts = [(t // 8, 8 - t % 8 if reverse else t % 8) for t in events]
            assert all(3 <= s <= 5 for _, s in parts)
            groups.append(tuple(sorted(parts)))
    return tuple(groups)


def check():
    counts = Counter()
    _, readers, circuits, chart, _ = Q["LAB"]["layout"](202)
    assert [u for u, *_ in readers] == [65266, 65180, 64128]
    for rev in (0, 1):
        baseline = None
        branches = M["load"](M["HERE"] / f"books202-{rev}.json.gz")
        branches["4/0/4"] = M["load"](M["HERE"] / "complement.json.gz")[f"202/{rev}"]
        measured = {}
        for name, setting in (
            ("0/0/0", "fff"),
            ("4/0/4", "ofo"),
            ("0/4/0", "fof"),
            (None, "ooo"),
        ):
            row = archive[f"202/{rev}"][setting]
            books, purchases = Q["validate_release"](chart, circuits, setting, row)
            invoices = []
            for reader, mode in zip(readers, setting, strict=True):
                u = reader[0]
                bids = purchases.get(str(u), [])
                assert len(bids) == (12 if setting in ("fff", "ofo") else 0)
                prices, n = Q["phases"](
                    reader, chart, books, row[0], mode, 6, bids, counts, 6
                )
                assert n == 12 and sum(prices) == 126
                invoices.append(tuple(prices))
            measured[setting] = invoices
            if name is None:
                continue
            standard = source[f"202/0/0/{rev}"][name]
            branch = branches[name]
            assert branch["early"] == standard["early"]
            assert len(standard["books"]) == 10
            assert [
                (int(a), int(b), d, k, j) for a, b, d, _, k, j in branch["early"]
            ] == [(a, b, d, k, j) for a, b, d, _, k, j in row[0]]
            for w, page in standard["books"].items():
                if w in branch["chart"]:
                    out, incoming = branch["chart"][w]
                    assert chart[int(w)] == (tuple(out), tuple(incoming[::-1]))
                assert normalized(page, True) == normalized(row[1][w], False)
                counts["pages"] += 1
            for k in (1, 3):
                sig, ds, _ = M["differences"](branch, k, standard)
                if baseline is None:
                    baseline = sig, ds
                assert baseline == (sig, ds)
                counts["surveys"] += 1
        for a, b, c, d in zip(
            *(measured[s] for s in ("fff", "ofo", "fof", "ooo")), strict=True
        ):
            assert sorted([a, d]) == sorted([b, c]) and d == a[2:] + a[:2]
        for dose, (dist, _) in baseline[1].items():
            left, right, chord = dist
            p = (left + right - chord) / 2
            assert p > 0 and left * right > p * p
            if rev == 0 and dose == 96:
                assert left == right == F(377, 288) and chord == F(484, 288)
                d2 = chord / 2
                assert d2 == F(121, 144) and left - d2 == p == F(135, 288)
            else:
                # A single projection d would require a rank-one
                # residual Gram matrix in the remaining dimension.
                assert (left - F(121, 144)) * (right - F(121, 144)) != p * p
    assert (
        counts["surveys"] == 12 and counts["pages"] == 60 and counts["purchases"] == 144
    )
    print("Two collars, 60 normalized pages, 12 survey cuts, 144 prices plus controls.")
    print("On collar 28 at dose 96 the orthogonal projections have d = 11/12.")
    print(
        "All four local price totals are 126 per site. A common additive price cannot supply the gap and dispersion."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
